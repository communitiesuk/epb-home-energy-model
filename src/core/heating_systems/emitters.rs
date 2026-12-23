/// This module provides objects to represent radiator and underfloor emitter systems.
use crate::compare_floats::{max_of_2, min_of_2};
use crate::core::energy_supply::energy_supply::EnergySupplyConnection;
use crate::core::external_conditions::ExternalConditions;
use crate::core::heating_systems::common::SpaceHeatingService;
use crate::core::heating_systems::heat_pump::{
    BufferTankEmittersData, BufferTankEmittersDataWithResult,
};
use crate::core::material_properties::WATER;
use crate::core::pipework::Pipework;
use crate::core::simulation_time::Timestep;
use crate::core::solvers::solve_ivp::TerminatingEvent;
use crate::core::solvers::{
    bisect::bisect, fsolve, root, solve_ivp::solve_ivp, solve_ivp::OdeResult,
};
use crate::core::space_heat_demand::zone::SimpleZone;
use crate::core::units::{
    JOULES_PER_KILOJOULE, KILOJOULES_PER_KILOWATT_HOUR, LITRES_PER_CUBIC_METRE,
    MILLIMETRES_IN_METRE, SECONDS_PER_MINUTE, WATTS_PER_KILOWATT,
};
use crate::input::{
    EcoDesignController, EcoDesignControllerClass, FanSpeedData, FancoilTestData, WaterPipework,
    WaterPipeworkLocation, WetEmitter as WetEmitterInput,
};
use crate::output::OutputEmitters;
use crate::statistics::np_interp;
use crate::StringOrNumber;
use accurate::{sum::Sum2, traits::*};
use anyhow::{anyhow, bail};
use approx::relative_eq;
use atomic_float::AtomicF64;
use educe::Educe;
use itertools::Itertools;
use ordered_float::OrderedFloat;
use parking_lot::RwLock;
use std::fmt::Debug;
use std::ops::Deref;
use std::sync::atomic::Ordering;
use std::sync::Arc;

/// Convert flow temperature to return temperature using the 6/7th rule.
///
/// Parameters:
///     `flow_temp_celsius` - Flow temperature in degrees Celsius.
///
///     Returns:
///     float: Return temperature in degrees Celsius.
pub fn convert_flow_to_return_temp(flow_temp_celsius: f64) -> f64 {
    (6.0 / 7.0) * flow_temp_celsius
}

#[derive(Educe)]
#[educe(Debug)]
pub(crate) struct Emitters {
    thermal_mass: ExcludingFancoilField<f64>,
    emitters: Vec<Arc<WetEmitter>>,
    pipework_list: Vec<Pipework>,
    temp_diff_emit_dsgn: f64,
    heat_source: Arc<RwLock<SpaceHeatingService>>,
    #[educe(Debug(ignore))]
    zone: Arc<dyn SimpleZone>,
    external_conditions: Arc<ExternalConditions>,
    with_buffer_tank: bool,
    variable_flow_data: VariableFlowData,
    bypass_fraction_recirculated: f64,
    design_flow_temp: f64,
    ecodesign_controller_fields: Option<EcoDesignControllerFields2367>,
    temp_emitter_prev: AtomicF64,
    target_flow_temp: AtomicF64, // In Python this is set from inside demand energy and does not exist before then
    output_detailed_results: bool,
    emitters_detailed_results: Option<Arc<RwLock<Vec<Option<OutputEmitters>>>>>,
    energy_supply_fan_coil_conn: Option<Arc<EnergySupplyConnection>>,
    min_flow_rate: f64,
    max_flow_rate: f64,
    fancoil: Option<Arc<WetEmitter>>,
    total_emitter_floor_area: f64,
    c_n_pairs: Arc<[(f64, f64)]>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum VariableFlowData {
    Yes,
    No { design_flow_rate: f64 },
}

impl From<VariableFlowData> for bool {
    fn from(v: VariableFlowData) -> Self {
        matches!(v, VariableFlowData::Yes)
    }
}

#[derive(Clone, Debug)]
enum WetEmitter {
    Radiator {
        c: f64,
        n: f64,
        frac_convective: f64,
    },
    Ufh {
        c: f64,
        n: f64,
        _system_performance_factor: f64,
        frac_convective: f64,
    },
    Fancoil {
        n_units: usize,
        frac_convective: f64,
        _test_data: FancoilTestData,
        temperature_data: Vec<Vec<f64>>,
        fan_power_data: Vec<StringOrNumber>,
    },
}

impl WetEmitter {
    fn frac_convective(&self) -> f64 {
        *match self {
            WetEmitter::Radiator {
                frac_convective, ..
            } => frac_convective,
            WetEmitter::Ufh {
                frac_convective, ..
            } => frac_convective,
            WetEmitter::Fancoil {
                frac_convective, ..
            } => frac_convective,
        }
    }

    fn c(&self) -> anyhow::Result<f64> {
        match self {
            WetEmitter::Radiator { c, .. } => Ok(*c),
            WetEmitter::Ufh { c, .. } => Ok(*c),
            WetEmitter::Fancoil { .. } => bail!("Fancoil emitters do not have a c value"),
        }
    }

    fn n(&self) -> anyhow::Result<f64> {
        match self {
            WetEmitter::Radiator { n, .. } => Ok(*n),
            WetEmitter::Ufh { n, .. } => Ok(*n),
            WetEmitter::Fancoil { .. } => bail!("Fancoil emitters do not have a n value"),
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum ExcludingFancoilField<T: Clone + Copy + Debug> {
    FancoilOnly,
    HasNonFancoilEmitters(T),
}

#[derive(Clone, Copy, Debug)]
/// The fields provided when ecodesign controller class is II, III, VI, or VII
struct EcoDesignControllerFields2367 {
    min_outdoor_temp: f64,
    max_outdoor_temp: f64,
    min_flow_temp: f64,
    max_flow_temp: f64,
}

impl Emitters {
    /// Construct an Emitters object
    ///
    /// Arguments:
    /// * `thermal_mass` - thermal mass of emitters, in kWh / K
    /// * `emitters` -- list of each emiiter characteristics, i.e. wet_emitter_type -- type of emitter: radiator, ufh (under floor heating), fancoil
    ///                    For Radiators:
    ///                        c -- constant from characteristic equation of emitters
    ///                            (e.g. derived from BS EN 442 tests)
    ///                        n -- exponent from characteristic equation of emitters
    ///                            (e.g. derived from BS EN 442 tests)
    ///                        frac_convective -- convective fraction for heating
    ///                    For UFH:
    ///                        equivalent_specific_thermal_mass -- Equivalent thermal mass per m² of floor area for under-floor heating systems in kJ/m²K
    ///                                                            calculated according to BEAMA guidance
    ///                        system_performance_factor -- Heat output per m² of floor area for under-floor heating systems in W/m²K
    ///                                                    (i.e. Kh from EN1264)
    ///                        emitter_floor_area -- Floor area of UFH emitter
    ///                        frac_convective -- convective fraction for heating (optional)
    ///                    For Fancoils:
    ///                        n_units -- Number of units of this specification of fancoil in Zone
    ///                        fancoil_test_data -- Manufacturer's data for fancoil unit
    /// * `pipework` -- list of each distribution pipework characteristics as required by pipework module with diameters in mm instead of m
    /// * `temp_diff_emit_dsgn` -- design temperature difference across the emitters, in deg C or K
    /// * `variable_flow` -- the heat source can modulate flow rate.
    /// * `design_flow_rate` -- constant flow rate if the heat source can´t modulate flow rate.
    /// * `min_flow_rate` -- minimum flow rate allowed.
    /// * `max_flow_rate` -- maximum flow rate allowed.
    /// * `bypass_fraction_recirculated` -- fraction of return back into flow water.
    /// * `heat_source` -- reference to an object representing the system (e.g.
    ///                    boiler or heat pump) providing heat to the emitters
    /// * `zone` -- reference to the Zone object representing the zone in which the
    ///                emitters are located
    /// * `energy_supply_fan_coil_conn` -- reference to EnergySupplyConnection object to capture fan energy
    ///                                   from Fancoil units.
    /// * `output_detailed_results` -- flag to create detailed emitter output results
    /// * `with_buffer_tank` -- True/False the emitters loop include a buffer tank (Only for HPs)
    pub(crate) fn new(
        thermal_mass: Option<f64>,
        emitters: &[WetEmitterInput],
        pipework: &[WaterPipework],
        temp_diff_emit_dsgn: f64,
        variable_flow: bool,
        design_flow_rate: Option<f64>,
        min_flow_rate: Option<f64>,
        max_flow_rate: Option<f64>,
        bypass_fraction_recirculated: Option<f64>,
        heat_source: Arc<RwLock<SpaceHeatingService>>,
        zone: Arc<dyn SimpleZone>,
        external_conditions: Arc<ExternalConditions>,
        ecodesign_controller: EcoDesignController,
        design_flow_temp: f64,
        initial_temp: f64,
        simulation_timestep_count: usize,
        energy_supply_fan_coil_conn: Option<Arc<EnergySupplyConnection>>,
        output_detailed_results: Option<bool>,
        with_buffer_tank: Option<bool>,
    ) -> anyhow::Result<Self> {
        let output_detailed_results = output_detailed_results.unwrap_or(false);
        let with_buffer_tank = with_buffer_tank.unwrap_or(false);
        let (variable_flow_data, min_flow_rate, max_flow_rate) = if variable_flow {
            if let (Some(min_flow_rate), Some(max_flow_rate)) = (min_flow_rate, max_flow_rate) {
                (
                    VariableFlowData::Yes,
                    min_flow_rate / SECONDS_PER_MINUTE as f64,
                    max_flow_rate / SECONDS_PER_MINUTE as f64,
                )
            } else {
                bail!("Both min_flow_rate and max_flow_rate are required if variable_flow is true")
            }
        } else if let Some(design_flow_rate) = design_flow_rate {
            let design_flow_rate = design_flow_rate / SECONDS_PER_MINUTE as f64; // l/min in input file, here converted to l/s
            (
                VariableFlowData::No { design_flow_rate },
                // For buffer tank calculations
                design_flow_rate,
                design_flow_rate,
            )
        } else {
            bail!("design_flow_rate is required if variable_flow is false")
        };
        let bypass_fraction_recirculated = bypass_fraction_recirculated.unwrap_or(0.0);

        let EcoDesignController {
            ecodesign_control_class,
            min_outdoor_temp,
            max_outdoor_temp,
            min_flow_temp,
        } = ecodesign_controller;

        let ecodesign_controller_fields = matches!(
            ecodesign_control_class,
            EcoDesignControllerClass::ClassII
                | EcoDesignControllerClass::ClassIII
                | EcoDesignControllerClass::ClassVI
                | EcoDesignControllerClass::ClassVII
        ).then(|| {
            anyhow::Ok(EcoDesignControllerFields2367 {
                min_outdoor_temp: min_outdoor_temp.ok_or_else(|| anyhow::anyhow!("`min_outdoor_temp` is required for emitters when `ecodesign_controller_class` is II, III, VI, or VII"))?,
                max_outdoor_temp: max_outdoor_temp.ok_or_else(|| anyhow::anyhow!("`max_outdoor_temp` is required for emitters when `ecodesign_controller_class` is II, III, VI, or VII"))?,
                min_flow_temp: min_flow_temp.ok_or_else(|| anyhow::anyhow!("`min_flow_temp` is required for emitters when `ecodesign_control_class` is II, III, VI, or VII"))?,
                max_flow_temp: design_flow_temp,
            })
        }).transpose()?;

        let floor_area = zone.area();
        let mut total_emitter_floor_area: f64 = Default::default();
        let mut fancoil: Option<Arc<WetEmitter>> = Default::default();

        let mut model_emitters: Vec<Option<Arc<WetEmitter>>> = vec![None; emitters.len()];

        let thermal_mass_before_processing_emitters = thermal_mass;

        let mut thermal_mass = thermal_mass;
        let mut radiators_without_mass: usize = Default::default();

        // 1. process radiators first
        for (i, emitter) in emitters.iter().enumerate() {
            if let WetEmitterInput::Radiator {
                exponent: n,
                frac_convective,
                length_based_fields,
                // thermal_mass: emitter_thermal_mass,
                // thermal_mass_per_m: emitter_thermal_mass_per_m,
                // constant,
                // constant_per_m,
                // length,
            } = emitter
            {
                // three cases here: either thermal_mass, thermal_mass_per_m with a length, or no thermal_mass at all
                let emitter_thermal_mass = length_based_fields.thermal_mass();

                // we should have either constant or constant_per_m with a length
                let constant = length_based_fields.constant();

                if let Some(emitter_thermal_mass) = emitter_thermal_mass {
                    thermal_mass = Some(thermal_mass.unwrap_or(0.) + emitter_thermal_mass);
                } else {
                    radiators_without_mass += 1;
                }

                model_emitters[i].replace(Arc::new(WetEmitter::Radiator {
                    c: constant,
                    n: *n,
                    frac_convective: *frac_convective,
                }));
            }
        }

        // Validation checks after radiator processing - only if radiators exist
        let has_radiators = emitters
            .iter()
            .any(|e| matches!(e, WetEmitterInput::Radiator { .. }));

        if has_radiators && thermal_mass.is_none() {
            bail!("Thermal Mass is required for Radiator type emitters")
            // Thermal_mass is a required input for radiators -
            // not underfloor. This is because the thermal mass of UFH is
            // included in the UFH-only 'equivalent_specific_thermal_mass' input.
            // The latter can only be calculated for UFH systems, by definition,
            // so could not mistakenly be entered for a radiator system.
            // But for a system containing mix of radiators and UFH, the thermal_mass
            // input is required - including only the thermal mass of the radiators.
        }

        if thermal_mass_before_processing_emitters.is_none() && radiators_without_mass > 0 {
            bail!(
                "Some radiators do not specify thermal_mass (or thermal_mass_per_m), 
                and no top-level thermal_mass is set on the distribution system to cover them.
                Either specify thermal_mass for every radiator, or set a top-level thermal_mass."
            );
        };
        // 2. process UFH emitters next
        for (i, emitter) in emitters.iter().enumerate() {
            if let WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass,
                system_performance_factor,
                emitter_floor_area,
                frac_convective,
            } = emitter
            {
                let n = 1.; // For UFH, BS EN 1264 and 11855 define this as 1 under normal circumstances
                let c = system_performance_factor * emitter_floor_area / WATTS_PER_KILOWATT as f64;
                total_emitter_floor_area += emitter_floor_area;

                // The thermal_mass input from assessor only includes radiators.
                // The equivalent_specific_thermal_mass for UFH (once converted to
                // the same units) needs to be added to this to get the total.
                let emitter_thermal_mass = equivalent_specific_thermal_mass * emitter_floor_area
                    / KILOJOULES_PER_KILOWATT_HOUR as f64;
                model_emitters[i].replace(Arc::new(WetEmitter::Ufh {
                    c,
                    n,
                    _system_performance_factor: *system_performance_factor,
                    frac_convective: *frac_convective,
                }));

                // Then add the thermal mass for this emitter to it

                thermal_mass = Some(thermal_mass.unwrap_or(0.) + emitter_thermal_mass);
            }
        }

        // 3. process fancoils last
        for (i, emitter) in emitters.iter().enumerate() {
            if let WetEmitterInput::Fancoil {
                n_units,
                frac_convective,
                fancoil_test_data,
            } = emitter
            {
                let test_data = Self::add_temperature_diff_zero(fancoil_test_data);
                let (temperature_data, fan_power_data) =
                    Self::format_fancoil_manufacturer_data(&test_data)?;

                let emitter = Arc::new(WetEmitter::Fancoil {
                    n_units: *n_units,
                    frac_convective: *frac_convective,
                    _test_data: test_data,
                    temperature_data,
                    fan_power_data,
                });
                model_emitters[i].replace(emitter.clone());

                // Only one specification in initial implementation
                fancoil.replace(emitter);
            }
        }

        // TODO (from Python) Calculate convective fraction for UFH from floor surface temperature Tf,
        // and the room air temperature, according the formula below.
        // Ta = self.__zone.temp_internal_air()  # room_air_temp
        // self.__frac_convective = ((8.92 * (Tf - Ta) ** 1.1 / (Tf - Ta)) - 5.5) / (8.92 * ( Tf - Ta ) ** 1.1 / ( Tf - Ta ))
        // Need to come up with a method to calculate floor surface temperature.

        let mut pipework_list: Vec<Pipework> = Vec::with_capacity(pipework.len());
        for pipework_input in pipework {
            if pipework_input.location == WaterPipeworkLocation::Internal {
                let pipework_emitter = Pipework::new(
                    pipework_input.location.into(),
                    pipework_input.internal_diameter_mm / MILLIMETRES_IN_METRE as f64,
                    pipework_input.external_diameter_mm / MILLIMETRES_IN_METRE as f64,
                    pipework_input.length,
                    pipework_input.insulation_thermal_conductivity,
                    pipework_input.insulation_thickness_mm / MILLIMETRES_IN_METRE as f64,
                    pipework_input.surface_reflectivity,
                    pipework_input.pipe_contents,
                )?;
                if fancoil.is_some() {
                    pipework_list.push(pipework_emitter);
                } else {
                    // Currently only uninsulated pipework are considered for distribution losses when combined with radiators
                    if relative_eq!(
                        pipework_input.insulation_thickness_mm,
                        0.,
                        max_relative = 1e-9
                    ) {
                        let (pw_c, pw_n, pw_thermal_mass) = pipework_emitter.c_n_equivalence();

                        // create a new radiator entry
                        let new_radiator = WetEmitter::Radiator {
                            c: pw_c,
                            n: pw_n,
                            frac_convective: 0.7,
                        };

                        thermal_mass = Some(
                            thermal_mass
                                .expect("thermal_mass expected to be set if there is at least one non fancoil emitter, and this model should not be created with no emitters")
                                + pw_thermal_mass,
                        );

                        // add it to the emitters list
                        model_emitters.push(Some(Arc::new(new_radiator)));
                    }
                }
            }
        }

        // Final initialisation checks:

        // Ensure total UFH area does not exceed zone area, allowing for rounding error in the
        // sum, so that UFH emitters covering exactly the zone floor area are accepted
        if total_emitter_floor_area > floor_area
            && !relative_eq!(total_emitter_floor_area, floor_area, epsilon = 1e-10)
        {
            bail!(
                "Total UFH area {total_emitter_floor_area} is bigger than Zone area {floor_area})"
            );
        }

        let model_emitters: Vec<Arc<WetEmitter>> = model_emitters
            .into_iter()
            .map(|emitter| emitter.ok_or_else(|| anyhow!("Emitter type unexpectedly not ingested")))
            .collect::<anyhow::Result<_>>()?;

        let c_n_pairs = Arc::from(
            model_emitters
                .iter()
                .flat_map(|emitter| match emitter.as_ref() {
                    WetEmitter::Radiator { c, n, .. } => Some((*c, *n)),
                    WetEmitter::Ufh { c, n, .. } => Some((*c, *n)),
                    WetEmitter::Fancoil { .. } => None,
                })
                .collect::<Vec<(f64, f64)>>(),
        );

        // Considering the big differences in the calculation for c, n type emitters (like Radiators and UFH)
        // and fancoils that use a implicit (manufacturer data driven) approach, the initial implementation
        // of several types of emitters does not allow for the mix of fancoils with other systems. This is
        // currently enforced through using flag_fancoil.
        // Ensure only one fancoil is defined and it is the sole emitter type
        if fancoil.is_some() && model_emitters.len() > 1 {
            bail!("Only one fancoil specification can be defined, and it must be the sole emitter type for the zone");
        }

        // collate thermal_mass to explicit take into account whether there is a fancoil or other types
        let thermal_mass =
            if fancoil.is_some() {
                ExcludingFancoilField::FancoilOnly
            } else {
                ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass.expect(
                    "Thermal mass was expected to have been resolved for non-fancoil emitters",
                ))
            };

        Ok(Self {
            thermal_mass,
            emitters: model_emitters,
            pipework_list,
            temp_diff_emit_dsgn,
            heat_source,
            zone,
            external_conditions,
            with_buffer_tank,
            variable_flow_data,
            bypass_fraction_recirculated,
            design_flow_temp,
            ecodesign_controller_fields,
            temp_emitter_prev: initial_temp.into(),
            target_flow_temp: 20.0.into(), // initial value, though expected to be updated before being used
            output_detailed_results,
            emitters_detailed_results: output_detailed_results
                .then(|| Arc::new(RwLock::new(vec![None; simulation_timestep_count]))),
            energy_supply_fan_coil_conn,
            min_flow_rate,
            max_flow_rate,
            fancoil,
            total_emitter_floor_area,
            c_n_pairs,
        })
    }

    /// Returns the total floor area used by the emitters, or 0 if there is no floor area used.
    pub(crate) fn total_emitter_floor_area(&self) -> f64 {
        self.total_emitter_floor_area
    }

    /// This function appends the product data with a row for delta_T = 0.0, if missing.
    /// At a delta_T = 0, the heat output is assumed to be equal to the fan power only.
    /// NB. The upstream Python version of this function modifies and returns the emitter object.
    /// This method, however, creates a new test data value to be added to the emitter that is part
    /// of the model.
    fn add_temperature_diff_zero(fancoil_test_data: &FancoilTestData) -> FancoilTestData {
        // Extract the fan speed data and fan power for the emitter
        let mut fan_speed_data = fancoil_test_data.fan_speed_data.clone();
        let fan_power_w = fancoil_test_data.fan_power_w.clone();

        // Check if temperature_diff 0.0 exists in the fan_speed_data
        if !fan_speed_data
            .iter()
            .any(|item| item.temperature_diff == 0.0)
        {
            // If missing, create the new entry with power_output as fan_power_W / 1000
            let power_output_zero = fan_power_w
                .iter()
                .map(|fpw| fpw / WATTS_PER_KILOWATT as f64)
                .collect::<Vec<f64>>();
            let new_entry = FanSpeedData {
                temperature_diff: 0.0,
                power_output: power_output_zero,
            };
            fan_speed_data.push(new_entry);
        }

        FancoilTestData {
            fan_speed_data,
            fan_power_w,
        }
    }

    pub fn temp_setpnt(&self, timestep: Timestep) -> Option<f64> {
        match self.heat_source.read().deref() {
            SpaceHeatingService::HeatPump(heat_pump) => heat_pump.temp_setpnt(timestep),
            SpaceHeatingService::Boiler(boiler) => boiler.temp_setpnt(timestep),
            SpaceHeatingService::HeatNetwork(heat_network) => {
                heat_network.temperature_setpnt(timestep)
            }
            SpaceHeatingService::HeatBattery(heat_battery) => heat_battery.temp_setpnt(timestep),
            #[cfg(test)]
            SpaceHeatingService::Mock => Some(20.),
        }
    }

    pub(crate) fn in_required_period(&self, timestep: Timestep) -> Option<bool> {
        match self.heat_source.read().deref() {
            SpaceHeatingService::HeatPump(heat_pump) => heat_pump.in_required_period(timestep),
            SpaceHeatingService::Boiler(boiler) => boiler.in_required_period(timestep),
            SpaceHeatingService::HeatNetwork(heat_network) => {
                heat_network.in_required_period(timestep)
            }
            SpaceHeatingService::HeatBattery(heat_battery) => {
                heat_battery.in_required_period(timestep)
            }
            #[cfg(test)]
            SpaceHeatingService::Mock => Some(true),
        }
    }

    pub(crate) fn frac_convective(&self, simtime: Timestep) -> f64 {
        if let Some(WetEmitter::Fancoil {
            frac_convective, ..
        }) = self.fancoil.as_ref().map(|f| f.as_ref())
        {
            return *frac_convective;
        }

        // For other systems
        let frac_convective: Vec<f64> = self
            .emitters
            .iter()
            .map(|emitter| emitter.frac_convective())
            .collect();

        // weighted average for each emitter
        let power_total_weight = self.power_output_emitter_weight(simtime);

        (0..frac_convective.len())
            .map(|i| power_total_weight[i] * frac_convective[i])
            .sum_with_accumulator::<Sum2<_>>()
    }

    /// Weighted average of emitter power output
    fn power_output_emitter_weight(&self, simtime: Timestep) -> Vec<f64> {
        let t_rm = 20.; // assumed internal air temperature

        // flow and return temperatures
        let (flow_temp, return_temp) = self.temp_flow_return(simtime);
        let t_e = (flow_temp + return_temp) / 2.;

        let power_total_weight = if t_e > t_rm {
            let (power_total, power_total_list) = self.emitters.iter().fold(
                <(f64, Vec<f64>)>::default(),
                |(mut power_total, mut power_total_list), emitter| {
                    let power_emitter = if let (Ok(c), Ok(n)) = (emitter.c(), emitter.n()) {
                        c * (t_e - t_rm).powf(n)
                    } else {
                        panic!("Fancoil emitter, or an emitter with no c and n values, was logically not expected here");
                    };
                    power_total += power_emitter;
                    power_total_list.push(power_emitter);

                    (power_total, power_total_list)
                },
            );

            power_total_list
                .iter()
                .map(|power_emitter| power_emitter / power_total)
                .collect_vec()
        } else {
            vec![1.0 / self.emitters.len() as f64; self.emitters.len()]
        };

        // If this error is triggered, then there is probably an error in the code above
        // NB. debug_* assertions are elided for production builds
        let six_dec_places_divisor = 1e6;
        let weight_sum = (power_total_weight
            .iter()
            .copied()
            .sum_with_accumulator::<Sum2<_>>()
            * six_dec_places_divisor)
            .round()
            / six_dec_places_divisor;
        debug_assert!(
            relative_eq!(weight_sum, 1.0, epsilon = 1e-6, max_relative = 1e-9),
            "ERROR: Sum of emitter weightings should equal 1.0, not {}",
            weight_sum
        );

        power_total_weight
    }

    pub(crate) fn temp_flow_return(&self, timestep: Timestep) -> (f64, f64) {
        // matches implicitly against classes II, III, VI, and VII
        let flow_temp = if let Some(EcoDesignControllerFields2367 {
            min_outdoor_temp,
            max_outdoor_temp,
            min_flow_temp,
            max_flow_temp,
        }) = self.ecodesign_controller_fields
        {
            // A heater flow temperature control that varies the flow temperature of
            // water leaving the heat dependant upon prevailing outside temperature
            // and selected weather compensation curve.
            //
            // They feature provision for manual adjustment of the weather
            // compensation curves and therby introduce a technical risk that optimal
            // minimised flow temperatures are not always achieved.

            // use weather temperature at the timestep
            let outside_temp = self.external_conditions.air_temp(timestep);

            // set outdoor and flow temp limits for weather compensation curve
            if outside_temp < min_outdoor_temp {
                max_flow_temp
            } else if outside_temp > max_outdoor_temp {
                min_flow_temp
            } else {
                // Interpolate
                // Note: A previous version used numpy interpolate, but this
                //        seemed to be giving incorrect results, so interpolation
                //        is implemented manually here.
                min_flow_temp
                    + (outside_temp - max_outdoor_temp)
                        * ((max_flow_temp - min_flow_temp) / (min_outdoor_temp - max_outdoor_temp))
            }
        } else {
            self.design_flow_temp
        };

        // NOTE Python uses math.isclose here with a relative tolerance which will be slightly different
        let return_temp = if flow_temp > 70.0 || relative_eq!(flow_temp, 70.0, max_relative = 1e-9)
        {
            60.0
        } else {
            flow_temp * 6.0 / 7.0
        };

        (flow_temp, return_temp)
    }

    /// Calculate emitter output at given emitter and room temp
    ///
    /// Power output from emitter (eqn from 2020 ASHRAE Handbook p644):
    ///            power_output = c * (T_E - T_rm) ^ n
    ///        where:
    ///            T_E is mean emitter temperature
    ///            T_rm is air temperature in the room/zone
    ///            c and n are characteristic of the emitters (e.g. derived from BS EN 442 tests)
    ///
    /// NB. this method will panic if called where there are fancoils amongst the emitters.
    pub fn power_output_emitter(&self, temp_emitter: f64, temp_rm: f64) -> f64 {
        self.emitters.iter().map(|emitter| {
            if let (Ok(c), Ok(n)) = (emitter.c(), emitter.n()) {
                c * (0_f64).max(temp_emitter - temp_rm).powf(n)
            } else {
                panic!("Fancoil emitter, or an emitter with no c and n values, was logically not expected here");
            }
        }).sum::<f64>()
    }

    /// Calculate emitter temperature that gives required power output at given room temp
    ///
    /// Power output from emitter (eqn from 2020 ASHRAE Handbook p644):
    ///            power_output = c * (T_E - T_rm) ^ n
    ///        where:
    ///            T_E is mean emitter temperature
    ///            T_rm is air temperature in the room/zone
    ///            c and n are characteristic of the emitters (e.g. derived from BS EN 442 tests)
    ///        Rearrange to solve for T_E
    ///
    /// Panics if called when one of the emitters is a fancoil.
    pub fn temp_emitter_req(&self, power_emitter_req: f64, temp_rm: f64) -> anyhow::Result<f64> {
        // extract out c and n values from emitters so we don't need to hold a reference to emitters
        // in following function
        let c_n_pairs = self.extract_c_n_pairs();

        let func_temp_emitter_req = |temp_emitter: f64| {
            power_emitter_req
                - c_n_pairs
                    .iter()
                    .map(|&(c, n)| c * (temp_emitter - temp_rm).powf(n))
                    .sum_with_accumulator::<Sum2<_>>()
        };

        fsolve(func_temp_emitter_req, temp_rm + 10.)
    }

    /// Extract out c and n values from emitters so we don't need to hold a reference to emitters elsewhere
    /// Panics if called when one of the emitters is a fancoil.
    fn extract_c_n_pairs(&self) -> Arc<[(f64, f64)]> {
        self.c_n_pairs.clone()
    }

    pub(crate) fn func_temp_emitter_change_rate(
        &self,
        power_input: f64,
        thermal_mass: f64,
    ) -> impl Fn(f64, &[f64; 1]) -> [f64; 1] {
        /*
            Differential eqn for change rate of emitter temperature, to be solved iteratively

            Derivation:

            Heat balance equation for radiators:
                (T_E(t) - T_E(t-1)) * K_E / timestep = power_input - power_output
            where:
                T_E is mean emitter temperature
                K_E is thermal mass of emitters

            Power output from emitter (eqn from 2020 ASHRAE Handbook p644):
                power_output = c * (T_E(t) - T_rm) ^ n
            where:
                T_rm is air temperature in the room/zone
                c and n are characteristic of the emitters (e.g. derived from BS EN 442 tests)

            Substituting power output eqn into heat balance eqn gives:
                (T_E(t) - T_E(t-1)) * K_E / timestep = power_input - c * (T_E(t) - T_rm) ^ n

            Rearranging gives:
                (T_E(t) - T_E(t-1)) / timestep = (power_input - c * (T_E(t) - T_rm) ^ n) / K_E
            which gives the differential equation as timestep goes to zero:
                d(T_E)/dt = (power_input - c * (T_E - T_rm) ^ n) / K_E

            If T_rm is assumed to be constant over the time period, then the rate of
            change of T_E is the same as the rate of change of deltaT, where:
                deltaT = T_E - T_rm

            Therefore, the differential eqn can be expressed in terms of deltaT:
                d(deltaT)/dt = (power_input - c * deltaT(t) ^ n) / K_E

            This can be solved for deltaT over a specified time period using the
            solve_ivp function from scipy.
        */

        let c_n_pairs = self.extract_c_n_pairs();

        Self::func_temp_emitter_change_rate_pure(c_n_pairs, thermal_mass, power_input)
    }

    fn func_temp_emitter_change_rate_pure(
        c_n_pairs: Arc<[(f64, f64)]>,
        thermal_mass: f64,
        power_input: f64,
    ) -> impl Fn(f64, &[f64; 1]) -> [f64; 1] {
        move |_t, temp_diff: &[f64; 1]| -> [f64; 1] {
            [(power_input
                - c_n_pairs
                    .iter()
                    .map(|&(c, n)| c * 0_f64.max(temp_diff[0]).powf(n))
                    .sum_with_accumulator::<Sum2<_>>())
                / thermal_mass]
        }
    }

    /// Calculate emitter temperature after specified time with specified power input
    fn temp_emitter(
        &self,
        time_start: f64,
        time_end: f64,
        temp_emitter_start: f64,
        temp_rm: f64,
        power_input: f64,
        temp_emitter_max: Option<f64>,
        thermal_mass: f64, // passing as explicit param as it is expected that this is available at calling point
    ) -> anyhow::Result<(f64, Option<f64>)> {
        let c_n_pairs = self.extract_c_n_pairs();

        Self::temp_emitter_pure(
            c_n_pairs,
            thermal_mass,
            time_start,
            time_end,
            temp_emitter_start,
            temp_rm,
            power_input,
            temp_emitter_max,
        )
    }

    fn temp_emitter_pure(
        c_n_pairs: Arc<[(f64, f64)]>,
        thermal_mass: f64,
        time_start: f64,
        time_end: f64,
        temp_emitter_start: f64,
        temp_rm: f64,
        power_input: f64,
        temp_emitter_max: Option<f64>,
    ) -> anyhow::Result<(f64, Option<f64>)> {
        // Calculate emitter temp at start of timestep
        let temp_diff_start = temp_emitter_start - temp_rm;

        let event_func = temp_emitter_max.map(|temp_emitter_max| {
            let temp_diff_max = temp_emitter_max - temp_rm;

            move |_t: f64, y: &[f64; 1]| -> f64 { y[0] - temp_diff_max }
        });
        let terminating_events = event_func
            .as_ref()
            .map(|event_func| TerminatingEvent::new(event_func, None));

        // Get function representing change rate equation and solve iteratively
        let func_temp_emitter_change_rate =
            Self::func_temp_emitter_change_rate_pure(c_n_pairs, thermal_mass, power_input);

        let temp_diff_emitter_rm_results = solve_ivp(
            func_temp_emitter_change_rate,
            (time_start, time_end),
            [temp_diff_start],
            terminating_events.as_slice(),
            None,
            None,
        )?;

        // Get time at which emitters reach max. temp
        let OdeResult { y, event, .. } = temp_diff_emitter_rm_results;

        let time_temp_diff_max_reached: Option<f64> = event.map(|(_, t)| t);

        let temp_diff_emitter_rm_final = y[0];
        let temp_emitter = temp_rm + temp_diff_emitter_rm_final;

        Ok((temp_emitter, time_temp_diff_max_reached))
    }

    fn format_fancoil_manufacturer_data(
        fancoil_test_data: &FancoilTestData,
    ) -> anyhow::Result<(Vec<Vec<f64>>, Vec<StringOrNumber>)> {
        let FancoilTestData {
            fan_speed_data,
            fan_power_w,
        } = fancoil_test_data;

        let temperature_data = fan_speed_data
            .iter()
            .map(|entry| {
                let mut row = vec![entry.temperature_diff];
                row.extend(entry.power_output.iter());
                row
            })
            .collect_vec();

        // Check all the fan speed lists are of the same length
        if let Some(first_row_length) = temperature_data.first().map(|row| row.len()) {
            if !temperature_data
                .iter()
                .all(|row| row.len() == first_row_length)
            {
                bail!("Fan speed lists of fancoil manufacturer data differ in length")
            }
        } else {
            bail!("Fan speed data is unexpectedly empty")
        }

        // Prepare fan power data
        let fan_power_data: Vec<StringOrNumber> = {
            let mut row = vec!["Fan power (W)".into()];
            row.extend(fan_power_w.iter().map(|power| StringOrNumber::from(*power)));
            row
        };

        // Check if the length of fan power matches the number of power outputs
        // (subtract 1 because of the temperature_diff column)
        if fan_power_w.len() != temperature_data[0].len() - 1 {
            bail!("Fan power data length does not match the length of fan speed data",)
        }

        Ok((temperature_data, fan_power_data))
    }

    /// Calculate the power output (kW) from fan coil manufacturer data.
    /// For a given delta T, interpolate values for each fan speed column, and
    /// the maximum is calculated. The actual power output is the minimum between this maximum and
    /// the heat demanded.
    ///
    /// Parameters:
    /// * `delta_T_fancoil` (float): temp dif between primary circuit water temp (average of flow and return temp)
    ///                          and room air temp.
    /// * `temperature_data` (array): product data relating to temperature diff from manufacturer.
    /// * `fan_power_data` (array): product data relating to fan power from manufacturer
    /// * `power_req_from_fan_coil` (float): in kW.
    ///
    ///        Returns:
    ///        Tuple containing the actual power output, fan power and fraction of timestep running.
    fn fancoil_output(
        &self,
        delta_t_fancoil: f64,
        temperature_data: &[Vec<f64>],
        fan_power_data: &[StringOrNumber],
        power_req_from_fan_coil: f64,
    ) -> (f64, f64, f64) {
        let delta_t_values = temperature_data.iter().map(|row| row[0]).collect_vec();
        let _min_delta_t = delta_t_values.iter().min_by(|a, b| a.total_cmp(b));

        let fan_power_values = fan_power_data[1..].iter().map(<f64>::from);

        // Parsing product data to get outputs and fan speeds
        let interpolated_outputs: Vec<_> = (1..temperature_data[0].len())
            .map(|col| {
                let output_values_for_fan_speed = temperature_data.iter().map(|row| row[col]);
                let delta_t_output_pairs = delta_t_values.iter().zip(output_values_for_fan_speed);
                let unique_delta_t_output_pairs =
                    delta_t_output_pairs.unique_by(|&(&a, b)| (OrderedFloat(a), OrderedFloat(b)));
                let sorted_delta_t_output_pairs = unique_delta_t_output_pairs
                    .map(|(&a, b)| (OrderedFloat(a), OrderedFloat(b)))
                    .sorted()
                    .map(|(a, b)| (a.0, b.0));
                let (sorted_delta_t_values, sorted_output_values_for_fan_speed): (
                    Vec<f64>,
                    Vec<f64>,
                ) = sorted_delta_t_output_pairs.unzip();

                // Find the min and max values from the output
                let _min_output_value = sorted_output_values_for_fan_speed
                    .iter()
                    .min_by(|a, b| a.total_cmp(b))
                    .expect("Expected at least one output value");
                let _max_output_value = sorted_output_values_for_fan_speed
                    .iter()
                    .max_by(|a, b| a.total_cmp(b))
                    .expect("Expected at least one output value");

                // TODO (from Python): Currently interpolation follows a linear equation. We think it can be improved with
                // an equation of the form output = c + a * deltaT ^ b that gives a good fit (where c is the fan power)

                // Interpolate value for the given delta T and fan speed output column
                // NB. fill values are specified here in Python, not yet implemented in Rust (TODO?)
                np_interp(
                    delta_t_fancoil,
                    &sorted_delta_t_values,
                    &sorted_output_values_for_fan_speed,
                )
            })
            .collect_vec();

        let fancoil_max_output = *interpolated_outputs
            .iter()
            .max_by(|a, b| a.total_cmp(b))
            .expect("Expected at least one output value");
        let fancoil_min_output = *interpolated_outputs
            .iter()
            .min_by(|a, b| a.total_cmp(b))
            .expect("Expected at least one output value");

        let mut actual_output = power_req_from_fan_coil.min(fancoil_max_output);
        let fraction_timestep_running = if relative_eq!(fancoil_min_output, 0., epsilon = 1e-10) {
            1.
        } else {
            1f64.min(actual_output / fancoil_min_output)
        };

        let fan_power_value = if actual_output < 0.
            || relative_eq!(actual_output, 0., epsilon = 1e-10, max_relative = 1e-9)
        {
            actual_output = 0.;
            0.
        } else {
            let interpolated_output_pairs = interpolated_outputs.iter().zip(fan_power_values);
            let unique_interpolated_output_pairs =
                interpolated_output_pairs.unique_by(|&(&a, b)| (OrderedFloat(a), OrderedFloat(b)));
            let sorted_interpolated_output_pairs = unique_interpolated_output_pairs
                .map(|(&a, b)| (OrderedFloat(a), OrderedFloat(b)))
                .sorted()
                .map(|(a, b)| (a.0, b.0));
            let (sorted_interpolated_values, sorted_fan_power_values): (Vec<f64>, Vec<f64>) =
                sorted_interpolated_output_pairs.unzip();

            // Find the min and max fan power values
            let _min_fan_power_value = sorted_fan_power_values
                .iter()
                .min_by(|a, b| a.total_cmp(b))
                .expect("Expected at least one fan power value");
            let _max_fan_power_value = sorted_fan_power_values
                .iter()
                .max_by(|a, b| a.total_cmp(b))
                .expect("Expected at least one fan power value");

            // TODO (from Python): Currently interpolation follows a linear equation. We think it can be improved with
            // an equation of form to be determined that gives a better fit

            // Interpolate fan power without extrapolation
            // NB. in the Python there are defined fill values, unimplemented here
            np_interp(
                actual_output,
                &sorted_interpolated_values,
                &sorted_fan_power_values,
            )
        };

        (actual_output, fan_power_value, fraction_timestep_running)
    }

    fn energy_required_from_heat_source(
        &self,
        energy_demand_heating_period: f64,
        time_heating_start: f64,
        timestep_length: f64,
        temp_rm_prev: f64,
        temp_emitter_heating_start: f64,
        temp_emitter_req: f64,
        temp_emitter_max: f64,
        temp_return: f64,
        temp_flow_target: f64,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, bool, Option<BufferTankEmittersDataWithResult>)> {
        // When there is some demand, calculate max. emitter temperature
        // achievable and emitter temperature required, and base calculation
        // on the lower of the two.

        // Calculate extra energy required for emitters to reach temp required
        // (matching on thermal mass variants is logically same as checking for fancoil)
        let energy_req_to_warm_emitters = match self.thermal_mass {
            ExcludingFancoilField::FancoilOnly => 0.0,
            ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass) => {
                thermal_mass * (temp_emitter_req - temp_emitter_heating_start)
            }
        };

        // Calculate energy input required to meet energy demand
        let energy_req_from_heat_source = max_of_2(
            energy_req_to_warm_emitters + energy_demand_heating_period,
            0.0,
        );
        // potential demand from buffer tank

        let energy_req_from_buffer_tank = energy_req_from_heat_source;

        // === Limit energy to account for maximum emitter temperature ===
        // If emitters are already above max. temp for this timestep,
        // then heat source should provide no energy until emitter temp
        // falls to maximum
        // Otherwise:
        let (energy_provided_by_heat_source_max_min, emitters_data_for_buffer_tank_with_result) =
            if self.fancoil.is_some()
                || temp_emitter_heating_start < temp_emitter_max
                || relative_eq!(
                    temp_emitter_heating_start,
                    temp_emitter_max,
                    epsilon = 1e-10,
                    max_relative = 1e-9
                )
            {
                // If emitters are below max. temp for this timestep, then max energy
                // required from heat source will depend on maximum warm-up rate,
                // which depends on the maximum energy output from the heat source
                let emitters_data_for_buffer_tank = self.with_buffer_tank.then(|| {
                    let power_req_from_buffer_tank = if (timestep_length - time_heating_start) < 0.0
                        || relative_eq!(timestep_length, time_heating_start, max_relative = 1e-9)
                    {
                        // If there is no time remaining in the timestep, then there
                        // is no power requirement (and we need to avoid div-by-zero)
                        0.0
                    } else {
                        energy_req_from_buffer_tank / (timestep_length - time_heating_start)
                    };

                    BufferTankEmittersData {
                        temp_emitter_req,
                        power_req_from_buffer_tank,
                        design_flow_temp: self.design_flow_temp,
                        target_flow_temp: temp_flow_target,
                        temp_rm_prev,
                        variable_flow: self.variable_flow_data.into(),
                        temp_diff_emit_design: self.temp_diff_emit_dsgn,
                        min_flow_rate: self.min_flow_rate,
                        max_flow_rate: self.max_flow_rate,
                    }
                });

                self.heat_source.read().energy_output_max(
                    temp_flow_target,
                    temp_return,
                    Some(time_heating_start),
                    emitters_data_for_buffer_tank,
                    timestep,
                )?
            } else {
                (Default::default(), None)
            };

        // picking thermal_mass variant is logical equivalent of picking between fancoil and non-fancoil emitters
        let (energy_req_from_heat_source_max, temp_emitter_max_is_final_temp) = match self
            .thermal_mass
        {
            ExcludingFancoilField::FancoilOnly => (energy_req_from_heat_source, true),
            ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass) => {
                // Radiators and/or UFH
                // Calculate time to reach max. emitter temp at max heat source output
                let power_output_max_min = energy_provided_by_heat_source_max_min / timestep_length;

                let (temp_emitter, time_temp_emitter_max_reached) = self.temp_emitter(
                    time_heating_start,
                    timestep_length,
                    temp_emitter_heating_start,
                    temp_rm_prev,
                    power_output_max_min,
                    Some(temp_emitter_max),
                    thermal_mass,
                )?;

                let (time_in_warmup_cooldown_phase, temp_emitter_max_reached) =
                    match time_temp_emitter_max_reached {
                        None => (timestep_length - time_heating_start, false),
                        Some(time) => (time - time_heating_start, true),
                    };

                // Before this time, energy output from heat source is maximum
                let energy_req_from_heat_source_before_temp_emitter_max_reached =
                    power_output_max_min * time_in_warmup_cooldown_phase;

                // After this time, energy output is amount needed to maintain
                // emitter temp (based on emitter output at constant emitter temp)
                let energy_req_from_heat_source_after_temp_emitter_max_reached = self
                    .power_output_emitter(temp_emitter, temp_rm_prev)
                    * (timestep_length - time_heating_start - time_in_warmup_cooldown_phase);

                // Total energy input req from heat source is therefore sum of energy
                // output required before and after max emitter temp reached
                let energy_req_from_heat_source_max =
                    energy_req_from_heat_source_before_temp_emitter_max_reached
                        + energy_req_from_heat_source_after_temp_emitter_max_reached;

                // The emitters are held at their maximum temperature for the rest of the
                // timestep if they reach it and the required temperature is at or above
                // it. They may reach it from below while warming, or from above while
                // cooling if the maximum has fallen since the previous timestep. If the
                // required temperature is below the maximum, the final emitter
                // temperature is instead calculated by solving the emitter heat balance.
                // The required and maximum temperatures can be computed equal by
                // different routes, so equality is tested within a tolerance.
                let temp_emitter_max_is_final_temp = temp_emitter_max_reached
                    && (temp_emitter_req > temp_emitter_max
                        || relative_eq!(temp_emitter_req, temp_emitter_max, epsilon = 1e-10));

                (
                    energy_req_from_heat_source_max,
                    temp_emitter_max_is_final_temp,
                )
            }
        };

        // Total energy input req from heat source is therefore lower of:
        // - energy output required to meet space heating demand
        // - energy output when emitters reach maximum temperature
        Ok((
            min_of_2(energy_req_from_heat_source, energy_req_from_heat_source_max),
            temp_emitter_max_is_final_temp,
            emitters_data_for_buffer_tank_with_result,
        ))
    }

    fn temp_emitter_prev(&self) -> f64 {
        self.temp_emitter_prev.load(Ordering::SeqCst)
    }

    fn energy_surplus_during_cooldown(
        &self,
        time_cooldown: f64,
        [timestep, energy_demand, temp_rm_prev]: [f64; 3],
        thermal_mass: f64, // passing as explicit param as it is expected thermal mass is available in caller's context
    ) -> anyhow::Result<f64> {
        let c_n_pairs = self.extract_c_n_pairs();
        let temp_emitter_prev = self.temp_emitter_prev();

        Self::energy_surplus_during_cooldown_pure(
            c_n_pairs,
            thermal_mass,
            temp_emitter_prev,
            time_cooldown,
            [timestep, energy_demand, temp_rm_prev],
        )
    }

    fn energy_surplus_during_cooldown_pure(
        c_n_pairs: Arc<[(f64, f64)]>,
        thermal_mass: f64,
        temp_emitter_prev: f64,
        time_cooldown: f64,
        [timestep, energy_demand, temp_rm_prev]: [f64; 3],
    ) -> anyhow::Result<f64> {
        let (time_emitter_no_heat_input, _) = Self::temp_emitter_pure(
            c_n_pairs,
            thermal_mass,
            0.0,
            time_cooldown,
            temp_emitter_prev,
            temp_rm_prev,
            0.0, // no heat from heat source during initial cool-down
            None,
        )?;
        let energy_released_from_emitters =
            thermal_mass * (temp_emitter_prev - time_emitter_no_heat_input);
        let energy_demand_cooldown = energy_demand * time_cooldown / timestep;

        let result = energy_released_from_emitters - energy_demand_cooldown;

        // If within a "close enough" threshold, treat as 0 to avoid bracketing error when running locally
        if result.abs() < 1e-15 {
            return Ok(0.);
        }

        Ok(result)
    }

    /// Calculate emitter cooling time and emitter temperature at this time
    fn calc_emitter_cooldown(
        &self,
        energy_demand: f64,
        temp_emitter_req: f64,
        temp_rm_prev: f64,
        thermal_mass: f64, // passing as explicit param as expected this value is available in caller context
        timestep: f64,
    ) -> anyhow::Result<(f64, f64)> {
        let temp_emitter_prev = self.temp_emitter_prev();
        Ok(if temp_emitter_prev < temp_emitter_req {
            (0.0, temp_emitter_prev)
        } else {
            // Calculate time that emitters are cooling down (accounting for
            // undershoot), during which the heat source does not provide any
            // heat, by iterating to find the end time which leads to the heat
            // output matching the energy demand accumulated so far during the
            // timestep
            // TODO (from Python) Is there a more efficient way to do this than iterating?

            // The starting guess below is the end of the timestep rather
            // than the start because at the start of the timestep the
            // function being solved will effectively be 0 minus 0, which
            // is not the result we are seeking (unless no other exists)

            let c_n_pairs = self.extract_c_n_pairs();
            let temp_emitter_prev = self.temp_emitter_prev();
            let root_func = Box::new(move |time_cooldown, args| {
                let c_n_pairs = c_n_pairs.clone();
                Self::energy_surplus_during_cooldown_pure(
                    c_n_pairs,
                    thermal_mass,
                    temp_emitter_prev,
                    time_cooldown,
                    args,
                )
                .expect("energy_surplus_during_cooldown failed to complete")
            });

            let time_cooldown = root(root_func, timestep, [timestep, energy_demand, temp_rm_prev])?;

            // Limit cooldown time to be within timestep
            let time_heating_start = 0f64.max(time_cooldown.min(timestep));
            // Calculate emitter temperature at heating start time
            let (time_emitter_heating_start, _) = self.temp_emitter(
                0.0,
                time_heating_start,
                temp_emitter_prev,
                temp_rm_prev,
                0.0, // No heat from heat source during initial cool-down
                None,
                thermal_mass,
            )?;

            (time_heating_start, time_emitter_heating_start)
        })
    }

    /// Demand energy from emitters and calculate how much energy can be provided.
    /// This function is called in a loop inside each timestep, where the return temp
    /// is recalculated in each iteration.
    ///
    /// Arguments:
    /// * `energy_demand` - in kWh
    /// * `temp_flow_target` - flow temp in C
    /// * `temp_return_target` - return temp in C
    /// * `update_heat_source_state` - if False, when heat_source.demand_energy is called,
    ///                                the heat source state does not change.
    /// * `update_temp_emitter_prev` - if False, the emitter temperature is not
    ///                                saved for next timestep.
    /// * `blended_temp_flow` - temp when there is bypass recirculated water.
    ///                         If no recirculated water, the it will be equal to the flow temp.
    /// * `energy_output_min` - coasting minimum output in kWh, used as the threshold
    ///                            at or below which the emitter coasts without heat
    ///                            source input.
    fn demand_energy_flow_return(
        &self,
        energy_demand: f64,
        temp_flow_target: f64,
        temp_return_target: f64,
        simtime: Timestep,
        update_heat_source_state: Option<bool>,
        update_temp_emitter_prev: Option<bool>,
        blended_temp_flow: Option<f64>,
        energy_output_min: f64,
    ) -> anyhow::Result<(f64, f64)> {
        let mut energy_demand = energy_demand;

        let update_heat_source_state = update_heat_source_state.unwrap_or(true);
        let update_temp_emitter_prev = update_temp_emitter_prev.unwrap_or(true);

        let timestep = simtime.step;
        let temp_rm_prev = self.zone.temp_internal_air();

        // Calculate target flow and return temperature
        let temp_emitter_max = if let Some(blended_temp_flow) = blended_temp_flow {
            (blended_temp_flow + temp_return_target) / 2.
        } else {
            (temp_flow_target + temp_return_target) / 2.
        };

        // Calculate emitter temperature required
        let power_emitter_req = energy_demand / timestep;
        let mut temp_emitter_req = if self.fancoil.is_some() {
            temp_emitter_max
        } else if power_emitter_req < 0. {
            // A negative net output target cannot be met by an emitter warmer than
            // the room, so the required emitter temperature is the room temperature
            // (giving zero steady-state output). This also avoids evaluating the
            // emitter power law for a negative output, which has no real solution
            // below room temperature. A zero target still solves to the room
            // temperature via temp_emitter_req, so is left to that path.
            temp_rm_prev
        } else {
            self.temp_emitter_req(power_emitter_req, temp_rm_prev)?
        };

        let mut emitters_data_for_buffer_tank: Option<BufferTankEmittersDataWithResult> = None;

        let mut temp_emitter_output = "n/a".into();
        let energy_coast_threshold = energy_output_min;
        let (
            time_heating_start,
            temp_emitter_heating_start,
            energy_req_from_heat_source,
            temp_emitter_max_is_final_temp,
            fan_energy_kwh,
        ) = if energy_demand < energy_coast_threshold
            || relative_eq!(
                energy_demand,
                energy_coast_threshold,
                epsilon = 1e-10,
                max_relative = 1e-9
            ) {
            // The emitter coasts (no heat source input) when the requested net output
            // does not exceed the coasting minimum output, i.e. the output the emitter
            // produces with the heat source off. An emitter warmer than the room sheds
            // its stored heat (positive coasting minimum); one below the room absorbs
            // heat as its mass warms (negative coasting minimum). A demand at or below
            // this minimum is already met by coasting, so the heat source stays off; a
            // demand above it engages the heat source to supply the increment the zone
            // requires.
            if self.fancoil.is_none() {
                // Coasting exchanges heat with the room with the heat source off,
                // so the emitter relaxes freely towards the room temperature.
                // Setting the required temperature to the room temperature makes
                // the cooldown a full free relaxation that delivers the coasting
                // minimum output, rather than halting at a demand-derived target.
                temp_emitter_req = temp_rm_prev;
            }
            (0.0, self.temp_emitter_prev(), 0.0, false, 0.0)
        } else {
            let (time_heating_start, temp_emitter_heating_start, fan_energy_kwh) = if let Some(
                WetEmitter::Fancoil {
                    n_units,
                    temperature_data,
                    fan_power_data,
                    ..
                },
            ) =
                self.fancoil.as_ref().map(|f| f.as_ref())
            {
                let n_units = *n_units as f64;
                let delta_t_fancoil = temp_emitter_max - temp_rm_prev;

                // Removing pipework internal distribution losses in space from energy demand to be delivered by fancoil
                let pw_heat_loss = self.pipework_list.iter().fold(0., |acc, pw| {
                    acc + pw.calculate_steady_state_heat_loss(temp_flow_target, temp_rm_prev)
                        * timestep
                        / WATTS_PER_KILOWATT as f64
                });
                energy_demand -= pw_heat_loss;

                let power_req_from_fan_coil = energy_demand / n_units / timestep;
                let (power_delivered_by_fancoil, fan_power_single_unit, fraction_timestep_running) =
                    self.fancoil_output(
                        delta_t_fancoil,
                        temperature_data,
                        fan_power_data,
                        power_req_from_fan_coil,
                    );
                // Adding back pipework internal distribution losses to power required from heat source
                let power_req_from_heat_source =
                    (power_delivered_by_fancoil - fan_power_single_unit) * n_units
                        + pw_heat_loss / timestep;
                let fan_power = fan_power_single_unit * n_units;
                energy_demand = (power_req_from_heat_source + fan_power) * timestep;
                let fan_energy_kwh =
                    fan_power / WATTS_PER_KILOWATT as f64 * timestep * fraction_timestep_running;
                if update_heat_source_state {
                    if let Some(conn) = self.energy_supply_fan_coil_conn.as_ref() {
                        conn.demand_energy(fan_energy_kwh, simtime.index);
                    }
                }

                // Emitters (fancoils) don't have a warning up or cooling down period:
                let time_heating_start = 0.0;
                let temp_emitter_heating_start = self.temp_emitter_prev();

                (
                    time_heating_start,
                    temp_emitter_heating_start,
                    fan_energy_kwh,
                )
            } else {
                let fan_energy_kwh = 0.;

                // in this context emitter is not a fancoil, so thermal_mass will always resolve to a number here
                let thermal_mass = if let ExcludingFancoilField::HasNonFancoilEmitters(
                    thermal_mass,
                ) = self.thermal_mass
                {
                    thermal_mass
                } else {
                    panic!("thermal_mass should always resolve to a number in this context as emitter is not a fancoil")
                };

                // Emitters (radiators and ufh) warming up or cooling down to a target temperature:
                // - First we calculate the time taken for the emitters to cool
                //   before the heating system activates, and the temperature that
                //   the emitters reach at this time. Note that the emitters will
                //   cool to below the target temperature so that the total heat
                //   output in this cooling period matches the demand accumulated so
                //   far in the timestep (assumed to be proportional to the fraction
                //   of the timestep that has elapsed)
                let (time_heating_start, temp_emitter_heating_start) = self.calc_emitter_cooldown(
                    energy_demand,
                    temp_emitter_req,
                    temp_rm_prev,
                    thermal_mass,
                    timestep,
                )?;

                (
                    time_heating_start,
                    temp_emitter_heating_start,
                    fan_energy_kwh,
                )
            };

            // Then, we calculate the energy required from the heat source in
            // the remaining part of the timestep - (full timestep for fancoils)
            let (
                energy_req_from_heat_source,
                temp_emitter_max_is_final_temp,
                new_emitters_data_for_buffer_tank,
            ) = self.energy_required_from_heat_source(
                (energy_demand - fan_energy_kwh) * (1.0 - time_heating_start / timestep),
                time_heating_start,
                timestep,
                temp_rm_prev,
                temp_emitter_heating_start,
                temp_emitter_req,
                temp_emitter_max,
                temp_return_target,
                temp_flow_target,
                simtime,
            )?;

            if let Some(new_emitters_data_for_buffer_tank) = new_emitters_data_for_buffer_tank {
                emitters_data_for_buffer_tank.replace(new_emitters_data_for_buffer_tank);
            }

            (
                time_heating_start,
                temp_emitter_heating_start,
                energy_req_from_heat_source,
                temp_emitter_max_is_final_temp,
                fan_energy_kwh,
            )
        };

        // Get energy output of heat source (i.e. energy input to emitters)
        // TODO (from Python) Instead of passing temp_flow_req into heating system module,
        // calculate average flow temp achieved across timestep?

        // Catering for the possibility of a BufferTank in the emitters' loop
        let (energy_provided_by_heat_source, _) = self.heat_source.write().demand_energy(
            energy_req_from_heat_source,
            temp_flow_target,
            temp_return_target,
            Some(time_heating_start),
            emitters_data_for_buffer_tank.and_then(|data| self.with_buffer_tank.then_some(data)),
            Some(update_heat_source_state),
            simtime,
        )?;

        let energy_released_from_emitters = match self.thermal_mass {
            ExcludingFancoilField::FancoilOnly => energy_provided_by_heat_source + fan_energy_kwh,
            ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass) => {
                // Calculate emitter temperature achieved at end of timestep.
                // Do not allow emitter temp to rise above maximum
                // Do not allow emitter temp to fall below room temp
                let temp_emitter = if temp_emitter_max_is_final_temp {
                    temp_emitter_max
                } else {
                    let power_provided_by_heat_source =
                        energy_provided_by_heat_source / (timestep - time_heating_start);
                    let (mut temp_emitter, time_temp_target_reached) = self.temp_emitter(
                        time_heating_start,
                        timestep,
                        temp_emitter_heating_start,
                        temp_rm_prev,
                        power_provided_by_heat_source,
                        Some(temp_emitter_req),
                        thermal_mass,
                    )?;
                    // If target emitter temperature is reached on warm-up, assume that
                    // this is maintained to the end of the timestep. This accounts for
                    // overshoot and stabilisation without having to model it explicitly
                    if temp_emitter_heating_start < temp_emitter_req
                        && time_temp_target_reached.is_some()
                    {
                        temp_emitter = temp_emitter_req;
                    }

                    temp_emitter
                };

                let temp_emitter = temp_emitter.max(temp_rm_prev);

                temp_emitter_output = StringOrNumber::Float(temp_emitter);

                let energy_released_from_emitters = energy_provided_by_heat_source
                    + thermal_mass * (self.temp_emitter_prev() - temp_emitter);

                // Save emitter temperature for next timestep
                if update_temp_emitter_prev {
                    self.temp_emitter_prev.store(temp_emitter, Ordering::SeqCst);
                }

                energy_released_from_emitters
            }
        };

        // If detailed results flag is set populate dict with values
        if self.output_detailed_results && update_heat_source_state {
            let result = OutputEmitters {
                simulation_time_idx: simtime.index,
                energy_demand,
                temp_emitter_required: temp_emitter_req,
                time_heating_start,
                energy_provided_by_heat_source,
                temp_emitter: temp_emitter_output,
                temp_emitter_max,
                energy_released_from_emitters,
                temp_flow_target,
                temp_return_target,
                temp_emitter_max_is_final_temp,
                energy_required_from_heat_source: energy_req_from_heat_source,
                fan_energy_kwh,
            };

            self.emitters_detailed_results
                .as_ref()
                .unwrap()
                .write()
                .insert(simtime.index, result.into());
        }

        Ok((energy_released_from_emitters, energy_req_from_heat_source))
    }

    /// Energy released from emitters after doing a previous loop
    /// that updates the return temperature.
    pub(crate) fn demand_energy(
        emitters: Arc<Self>,
        energy_demand: f64,
        simulation_time: Timestep,
    ) -> anyhow::Result<f64> {
        // ecodesign controls to determine flow temperature,
        // and 6/7th rule to calculate the initial return temperature
        let (temp_flow_target, temp_return_target) = emitters.temp_flow_return(simulation_time);

        // Coasting minimum output for this timestep, used as the threshold below
        // which the emitter coasts without heat source input. Calculated once and
        // passed through so the return-temperature iteration and the final call
        // use a consistent threshold.
        let energy_output_min = emitters.energy_output_min(simulation_time)?;

        let (temp_return_target, blended_temp_flow, _flow_rate_m3s) =
            Self::return_temp_from_flow_rate(
                emitters.clone(),
                energy_demand,
                temp_flow_target,
                temp_return_target,
                simulation_time,
                energy_output_min,
            )?;

        // Last call to demand_energy_flow_return that updates the heat source state and other internal variables
        // before going to the next timestep.
        let (energy_released_from_emitters, _) = emitters.demand_energy_flow_return(
            energy_demand,
            temp_flow_target,
            temp_return_target,
            simulation_time,
            Some(true),
            Some(true),
            Some(blended_temp_flow),
            energy_output_min,
        )?;

        Ok(energy_released_from_emitters)
    }

    /// Calculate the return temperature for a given flow temp.
    /// If, for a given design delta T, the corresponding flow rate is in
    /// the allowed range, then the return temp is given directly.
    /// If the flow rate is out of the allowed range or the flow rate is fixed,
    /// (no change with timesteps) then the return temp is calculated by iteration.
    /// If there is bypass recirculated water the blended temperature is returned too.
    ///
    /// Arguments:
    /// * `energy_demand` - in kWh
    /// * `temp_flow_target` - flow temp in C
    /// * `temp_return_target` - return temp in C
    /// * `energy_output_min` - coasting minimum output in kWh, passed through to
    ///                            demand_energy_flow_return as the coasting threshold.
    fn return_temp_from_flow_rate(
        emitters: Arc<Self>,
        energy_demand: f64,
        temp_flow_target: f64,
        mut temp_return_target: f64,
        simtime: Timestep,
        energy_output_min: f64,
    ) -> anyhow::Result<(f64, f64, f64)> {
        let update_heat_source_state = false;
        let update_temp_emitter_prev = false;
        let specific_heat_capacity = WATER.specific_heat_capacity() / JOULES_PER_KILOJOULE as f64;
        let density = WATER.density() * LITRES_PER_CUBIC_METRE as f64;

        let self_ref = emitters.as_ref();

        // The heat source can modulate the flow rate
        let flow_rate_m3s = match self_ref.variable_flow_data {
            VariableFlowData::Yes => {
                // The return temperature is calculated from temp_diff_emit_dsgn (not the 6/7th rule).
                temp_return_target = temp_flow_target - self_ref.temp_diff_emit_dsgn;
                let (energy_released_from_emitters, energy_required_from_heat_source) = emitters
                    .demand_energy_flow_return(
                        energy_demand,
                        temp_flow_target,
                        temp_return_target,
                        simtime,
                        Some(update_heat_source_state),
                        Some(update_temp_emitter_prev),
                        None,
                        energy_output_min,
                    )?;

                if energy_released_from_emitters < 0.
                    || energy_required_from_heat_source < 0.
                    || relative_eq!(
                        energy_required_from_heat_source,
                        0.,
                        epsilon = 1e-10,
                        max_relative = 1e-9
                    )
                {
                    return Ok((temp_flow_target, temp_flow_target, 0.0));
                }

                // The flow rate is calculated from energy_released_from_emitters and delta T
                let power_released_from_emitters = energy_released_from_emitters / simtime.step;
                let flow_rate_m3s = power_released_from_emitters
                    / (specific_heat_capacity * density * self_ref.temp_diff_emit_dsgn);
                let flow_rate = flow_rate_m3s * LITRES_PER_CUBIC_METRE as f64;

                let (flow_rate, flow_rate_in_range) = if flow_rate < self_ref.min_flow_rate {
                    (self_ref.min_flow_rate, false)
                } else if flow_rate > self_ref.max_flow_rate {
                    (self_ref.max_flow_rate, false)
                } else {
                    (flow_rate, true)
                };

                let flow_rate_m3s = flow_rate / LITRES_PER_CUBIC_METRE as f64;

                if flow_rate_in_range {
                    // The heat source can operate at this flow rate, so no need of loop.

                    // If there is bypass recirculated water, blended temp is calculated and return temp reduced accordingly.
                    let blended_temp_flow_target = emitters.blended_temp(
                        temp_flow_target,
                        temp_return_target,
                        self_ref.bypass_fraction_recirculated,
                    );
                    temp_return_target -= (blended_temp_flow_target - temp_flow_target).abs();
                    return Ok((temp_return_target, blended_temp_flow_target, flow_rate_m3s));
                }

                flow_rate_m3s
            }
            VariableFlowData::No { design_flow_rate } => {
                let (_energy_released_from_emitters, energy_required_from_heat_source) = emitters
                    .demand_energy_flow_return(
                    energy_demand,
                    temp_flow_target,
                    temp_return_target,
                    simtime,
                    update_heat_source_state.into(),
                    update_temp_emitter_prev.into(),
                    Default::default(),
                    energy_output_min,
                )?;

                if energy_required_from_heat_source < 0.
                    || relative_eq!(
                        energy_required_from_heat_source,
                        0.,
                        epsilon = 1e-10,
                        max_relative = 1e-9
                    )
                {
                    return Ok((temp_flow_target, temp_flow_target, 0.0));
                }
                design_flow_rate / LITRES_PER_CUBIC_METRE as f64
            }
        };

        // Loop when the flow rate is constant (design_flow_rate). The initial return temp is the 6/7th rule.
        // Also, for the case of variable flow rate with flow rate out of the allowed range.
        // In this case the initial return temp is calculated from the temp_diff_emit_dsgn.
        temp_return_target = Self::update_return_temp(
            emitters.clone(),
            energy_demand,
            temp_flow_target,
            temp_return_target,
            specific_heat_capacity,
            density,
            flow_rate_m3s,
            simtime,
            update_heat_source_state,
            update_temp_emitter_prev,
            energy_output_min,
        )?;

        // If there is bypass recirculated water, blended temp is calculated and return temp reduced accordingly.
        let blended_temp_flow_target = self_ref.blended_temp(
            temp_flow_target,
            temp_return_target,
            self_ref.bypass_fraction_recirculated,
        );
        temp_return_target -= (blended_temp_flow_target - temp_flow_target).abs();

        if self_ref.bypass_fraction_recirculated > 0. {
            // Loop again but this time using blended temp and initial reduced return temp.
            temp_return_target = Self::update_return_temp(
                emitters,
                energy_demand,
                blended_temp_flow_target,
                temp_return_target,
                specific_heat_capacity,
                density,
                flow_rate_m3s,
                simtime,
                update_heat_source_state,
                update_temp_emitter_prev,
                energy_output_min,
            )?;
        }

        Ok((temp_return_target, blended_temp_flow_target, flow_rate_m3s))
    }

    /// When there is bypass recirculated water, the blended temperature is calculated following
    /// the formula of final temperature of the water mixture T(final)=(m1*T1+m2*T2)/(m1+m2)
    fn blended_temp(
        &self,
        temp_flow_target: f64,
        temp_return_target: f64,
        bypass_fraction_recirculated: f64,
    ) -> f64 {
        (1. - bypass_fraction_recirculated) * temp_flow_target
            + bypass_fraction_recirculated * temp_return_target
    }

    /// Calculate the return temperature for a given flow temperature using fsolve.
    ///
    /// Arguments:
    /// * `energy_demand` - in kWh
    /// * `temp_flow_target` - flow temp in C
    /// * `temp_return_target` - initial guess for the return temperature.
    /// * `specific_heat_capacity` - water specific heat capacity (kJ/KgC)
    /// * `density` - water density (kg/m3)
    /// * `flow_rate_m3s` - flow rate (m3/s)
    /// * `update_heat_source_state` - if False then heat source state not updated.
    /// * `update_temp_emitter_prev` - if False then emitter temperature is not updated for next time step.
    /// * `energy_output_min` - coasting minimum output in kWh, passed through to
    ///                        demand_energy_flow_return as the coasting threshold.
    fn update_return_temp(
        emitters: Arc<Self>,
        energy_demand: f64,
        temp_flow_target: f64,
        _temp_return_target: f64,
        specific_heat_capacity: f64,
        density: f64,
        flow_rate_m3s: f64,
        simtime: Timestep,
        update_heat_source_state: bool,
        update_temp_emitter_prev: bool,
        energy_output_min: f64,
    ) -> anyhow::Result<f64> {
        let emitters = emitters.clone();
        let energy_difference = Box::new(move |temp_return: f64| -> anyhow::Result<f64> {
            let (energy_released_from_emitters, _) = emitters.demand_energy_flow_return(
                energy_demand,
                temp_flow_target,
                temp_return,
                simtime,
                Some(update_heat_source_state),
                Some(update_temp_emitter_prev),
                None,
                energy_output_min,
            )?;
            let power_released_from_emitters = energy_released_from_emitters / simtime.step;
            let calculated_power =
                specific_heat_capacity * density * flow_rate_m3s * (temp_flow_target - temp_return);

            // Should be zero at the correct temp_return
            let diff = power_released_from_emitters - calculated_power;

            if relative_eq!(diff, 0., epsilon = 1e-6, max_relative = 1e-9) {
                Ok(0.0)
            } else {
                Ok(diff)
            }
        });

        if energy_difference(temp_flow_target)? < 0. {
            return Ok(temp_flow_target);
        }

        let (temp_return_target, _) = bisect(energy_difference, 0., temp_flow_target, 1e-6)?;

        Ok(if temp_return_target > temp_flow_target {
            temp_flow_target
        } else {
            temp_return_target
        })
    }

    // Commented out in Python:
    //
    // /// Return the cumulative running time and throughput factor for the heat source
    // /// Arguments:
    // /// energy_demand -- in kWh
    // /// space_heat_running_time_cumulative
    // ///     -- running time spent on higher-priority space heating services
    // pub(crate) fn running_time_throughput_factor(
    //     &self,
    //     energy_demand: f64,
    //     space_heat_running_time_cumulative: f64,
    //     simulation_time: SimulationTimeIteration,
    // ) -> anyhow::Result<(f64, f64)> {
    //     let timestep = simulation_time.timestep;
    //     let temp_rm_prev = self.zone.temp_internal_air();
    //
    //     // Calculate target flow and return temperature
    //     let (temp_flow_target, temp_return_target) = self.temp_flow_return(&simulation_time);
    //     let temp_emitter_max = (temp_flow_target + temp_return_target) / 2.;
    //
    //     let energy_req_from_heat_source = 0.0;
    //
    //     let energy_req_from_heat_source = if energy_demand > 0. {
    //         // Emitters warming up or cooling down to a target temperature
    //         self.energy_required_from_heat_source(
    //             energy_demand,
    //             timestep,
    //             temp_rm_prev,
    //             temp_emitter_max,
    //             temp_return_target,
    //             simulation_time,
    //         )
    //         .0
    //     } else {
    //         // Emitters cooling down or at steady-state with heating off
    //         0.
    //     };
    //
    //     self.heat_source.read().running_time_throughput_factor(
    //         space_heat_running_time_cumulative,
    //         energy_req_from_heat_source,
    //         temp_flow_target,
    //         temp_return_target,
    //         simulation_time,
    //     )
    // }

    pub(crate) fn output_emitter_results(&self) -> Option<Vec<Option<OutputEmitters>>> {
        self.emitters_detailed_results
            .as_ref()
            .map(|results| results.read().clone())
    }

    /// Calculate minimum possible energy output
    pub(crate) fn energy_output_min(&self, simtime: Timestep) -> anyhow::Result<f64> {
        Ok(match self.thermal_mass {
            ExcludingFancoilField::FancoilOnly => 0.,
            ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass) => {
                let timestep = simtime.step;
                let temp_rm_prev = self.zone.temp_internal_air();

                let (temp_emitter, _) = self.temp_emitter(
                    0.0,
                    timestep,
                    self.temp_emitter_prev(),
                    temp_rm_prev,
                    0.0,
                    None,
                    thermal_mass,
                )?;
                let temp_emitter = temp_emitter.max(temp_rm_prev);

                // Calculate emitter output achieved at end of timestep
                thermal_mass * (self.temp_emitter_prev() - temp_emitter)
            }
        })
    }
}

#[derive(Clone, Debug)]
#[cfg_attr(test, derive(PartialEq))]
pub(crate) struct EmittersDetailedResult {
    timestep_index: usize,
    energy_demand: f64,
    temp_emitter_req: f64,
    time_heating_start: f64,
    energy_provided_by_heat_source: f64,
    temp_emitter: StringOrNumber,
    temp_emitter_max: f64,
    energy_released_from_emitters: f64,
    temp_flow_target: f64,
    temp_return_target: f64,
    temp_emitter_max_is_final_temp: bool,
    energy_req_from_heat_source: f64,
    fan_energy_kwh: f64,
}

impl EmittersDetailedResult {
    pub(crate) fn as_string_values(&self) -> Vec<String> {
        vec![
            self.timestep_index.to_string(),
            self.energy_demand.to_string(),
            self.temp_emitter_req.to_string(),
            self.time_heating_start.to_string(),
            self.energy_provided_by_heat_source.to_string(),
            self.temp_emitter.to_string(),
            self.temp_emitter_max.to_string(),
            self.energy_released_from_emitters.to_string(),
            self.temp_flow_target.to_string(),
            self.temp_return_target.to_string(),
            self.temp_emitter_max_is_final_temp.to_string(),
            self.energy_req_from_heat_source.to_string(),
            self.fan_energy_kwh.to_string(),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::energy_supply::energy_supply::EnergySupplyConnection;
    use crate::core::energy_supply::energy_supply::{EnergySupply, EnergySupplyBuilder};
    use crate::core::external_conditions::DaylightSavingsConfig;
    use crate::core::external_conditions::ShadingSegment;
    use crate::core::simulation_time::SimulationTime;
    use crate::core::simulation_time::SimulationTimeIterator;
    use crate::core::units::Orientation360;
    use crate::input::{ConstantFields, FuelType, LengthBasedRadiatorFields, ThermalMassFields};
    use crate::input::{PipeworkContents, WetEmitter as WetEmitterInput};
    use approx::assert_relative_eq;
    use parking_lot::RwLock;
    use rstest::fixture;
    use rstest::rstest;
    use serde_json::{json, Value};

    const EIGHT_DECIMAL_PLACES: f64 = 1e-7;

    #[fixture]
    fn simulation_time() -> SimulationTime {
        SimulationTime::new(0., 2., 0.25)
    }

    #[fixture]
    fn simulation_time_iterator() -> SimulationTimeIterator {
        simulation_time().iter()
    }

    #[fixture]
    fn external_conditions(simulation_time_iterator: SimulationTimeIterator) -> ExternalConditions {
        let wind_speeds = vec![3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4];
        let wind_directions = vec![200., 220., 230., 240., 250., 260., 260., 270.]
            .into_iter()
            .map(Into::into)
            .collect();
        let air_temps = vec![0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 20.0];
        let diffuse_horizontal_radiations = vec![333., 610., 572., 420., 0., 10., 90., 275.];
        let direct_beam_radiations = vec![420., 750., 425., 500., 0., 40., 0., 388.];
        let shading_segments = vec![
            ShadingSegment {
                start360: Orientation360::create_from_180(180.).unwrap(),
                end360: Orientation360::create_from_180(135.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(135.).unwrap(),
                end360: Orientation360::create_from_180(90.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(90.).unwrap(),
                end360: Orientation360::create_from_180(45.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(45.).unwrap(),
                end360: Orientation360::create_from_180(0.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(0.).unwrap(),
                end360: Orientation360::create_from_180(-45.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(-45.).unwrap(),
                end360: Orientation360::create_from_180(-90.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(-90.).unwrap(),
                end360: Orientation360::create_from_180(-135.).unwrap(),
                ..Default::default()
            },
            ShadingSegment {
                start360: Orientation360::create_from_180(-135.).unwrap(),
                end360: Orientation360::create_from_180(-180.).unwrap(),
                ..Default::default()
            },
        ]
        .into();
        ExternalConditions::new(
            &simulation_time_iterator,
            air_temps,
            wind_speeds,
            wind_directions,
            diffuse_horizontal_radiations,
            direct_beam_radiations,
            vec![0.2; 8760],
            51.42,
            -0.75,
            0,
            0,
            None,
            1.0,
            Some(1),
            Some(DaylightSavingsConfig::NotApplicable),
            false,
            false,
            shading_segments,
            None,
        )
        .unwrap()
    }

    #[fixture]
    fn heat_source() -> SpaceHeatingService {
        SpaceHeatingService::Mock
    }

    struct MockZone;

    impl SimpleZone for MockZone {
        fn temp_internal_air(&self) -> f64 {
            20.0
        }

        fn area(&self) -> f64 {
            80.0
        }
    }

    #[fixture]
    fn zone() -> Arc<dyn SimpleZone> {
        Arc::new(MockZone)
    }

    #[fixture]
    fn ecodesign_controller() -> EcoDesignController {
        EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassII,
            min_outdoor_temp: Some(-4.),
            max_outdoor_temp: Some(20.),
            min_flow_temp: Some(30.),
        }
    }

    fn emitters_fixture(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
        override_ecodesign_controller: Option<EcoDesignController>,
        with_buffer_tank: Option<bool>,
        min_max_flow: Option<(f64, f64)>,
        override_variable_flow: Option<bool>,
        override_design_flow_rate: Option<f64>,
        override_bypass_fraction_recirculated: Option<f64>,
        thermal_mass: Option<f64>,
        pipework: Option<Vec<WaterPipework>>,
        wet_emitters: Option<Value>,
    ) -> Emitters {
        let thermal_mass = thermal_mass.unwrap_or(thermal_mass_for_emitters());
        let temp_diff_emit_dsgn = 10.0;
        let ecodesign_controller = override_ecodesign_controller.unwrap_or(ecodesign_controller);

        let design_flow_temp = 55.;

        let with_buffer_tank = with_buffer_tank.unwrap_or(false);

        let wet_emitters: Vec<WetEmitterInput> =
            serde_json::from_value(wet_emitters.unwrap_or(json!([
                {
                    "wet_emitter_type": "radiator",
                    "c": 0.04,
                    "n": 1.2,
                    "frac_convective": 0.4
                },
                {
                    "wet_emitter_type": "radiator",
                    "c_per_m": 0.08,
                    "thermal_mass_per_m": 0.14,
                    "length": 0.5,
                    "n": 1.2,
                    "frac_convective": 0.4
                },
            ])))
            .unwrap();

        let pipework = pipework.unwrap_or(vec![WaterPipework {
            location: WaterPipeworkLocation::Internal,
            internal_diameter_mm: 10.0,
            external_diameter_mm: 12.0,
            length: 1.0,
            insulation_thermal_conductivity: 0.035,
            insulation_thickness_mm: 0.0,
            surface_reflectivity: false,
            pipe_contents: PipeworkContents::Water,
        }]);

        Emitters::new(
            Some(thermal_mass),
            &wet_emitters,
            &pipework,
            temp_diff_emit_dsgn,
            override_variable_flow.unwrap_or(true),
            override_design_flow_rate,
            Some(
                min_max_flow
                    .map(|min_max_flow| min_max_flow.0)
                    .unwrap_or(3.),
            ),
            Some(
                min_max_flow
                    .map(|min_max_flow| min_max_flow.1)
                    .unwrap_or(18.),
            ),
            Some(override_bypass_fraction_recirculated.unwrap_or(0.0)),
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            design_flow_temp,
            20.,
            simulation_time.total_steps(),
            None,
            false.into(),
            with_buffer_tank.into(),
        )
        .unwrap()
    }

    #[fixture]
    fn emitters(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        )
    }

    #[fixture]
    fn thermal_mass_for_emitters() -> f64 {
        0.07
    }

    #[fixture]
    fn energy_supply_conn(simulation_time: SimulationTime) -> EnergySupplyConnection {
        let energy_supply =
            EnergySupplyBuilder::new(FuelType::Electricity, simulation_time.iter().total_steps())
                .build()
                .unwrap();
        EnergySupply::connection(Arc::from(RwLock::from(energy_supply)), "main").unwrap()
    }

    #[fixture]
    fn fancoil_test_data() -> Value {
        json!({
        "fan_speed_data": [
            {
            "temperature_diff": 80.0,
            "power_output": [2.7, 3.6, 5, 5.3, 6.2, 7.4]
            },
            {
            "temperature_diff": 70.0,
            "power_output": [2.3, 3.1, 4.2, 4.5, 5.3, 6.3]
            },
            {
            "temperature_diff": 60.0,
            "power_output": [1.9, 2.6, 3.5, 3.8, 4.4, 5.3]
            },
            {
            "temperature_diff": 50.0,
            "power_output": [1.5, 2, 2.8, 3, 3.5, 4.2]
            },
            {
            "temperature_diff": 40.0,
            "power_output": [1.1, 1.5, 2.05, 2.25, 2.6, 3.15]
            },
            {
            "temperature_diff": 30.0,
            "power_output": [0.7, 0.97, 1.32, 1.49, 1.7, 2.09]
            },
            {
            "temperature_diff": 20.0,
            "power_output": [0.3, 0.44, 0.59, 0.73, 0.8, 1.03]
            },
            {
            "temperature_diff": 10.0,
            "power_output": [0, 0, 0, 0, 0, 0]
            }
        ],
        "fan_power_W": [15, 19, 25, 33, 43, 56]
        })
    }

    #[fixture]
    fn fancoil(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        fancoil_test_data: Value,
        simulation_time: SimulationTime,
    ) -> Emitters {
        let emitters = vec![serde_json::from_value(json!({
            "wet_emitter_type": "fancoil",
            "n_units": 1,
            "frac_convective": 0.4,
            "fancoil_test_data": fancoil_test_data,
            }
        ))
        .unwrap()];

        let pipework = [WaterPipework {
            location: WaterPipeworkLocation::Internal,
            internal_diameter_mm: 25.0,
            external_diameter_mm: 27.0,
            length: 10.0,
            insulation_thermal_conductivity: 0.035,
            insulation_thickness_mm: 38.0,
            surface_reflectivity: false,
            pipe_contents: PipeworkContents::Water,
        }];

        Emitters::new(
            None,
            &emitters,
            &pipework,
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source)),
            zone,
            Arc::new(external_conditions),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap()
    }

    // test_init_invalid_flow_rate from Python is unnecessary in Rust as these illegal states are made impossible by typing
    // test_init_bypass_fraction_recirculated is unnecessary to port to Rust as bounds of possible values are enforced within input

    #[rstest]
    fn test_init_output_detailed_results(
        fancoil: Emitters,
        fancoil_test_data: Value,
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) {
        assert!(fancoil.output_emitter_results().is_none());

        let fancoil_with_outputs = Emitters::new(
            None,
            &[WetEmitterInput::Fancoil {
                n_units: 1,
                frac_convective: 0.2,
                fancoil_test_data: serde_json::from_value(fancoil_test_data).unwrap(),
            }], // need non-empty set of emitters
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source)),
            zone,
            Arc::new(external_conditions),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();
        assert!(fancoil_with_outputs.output_emitter_results().is_some());
    }

    #[rstest]
    fn test_init_emitters(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        fancoil_test_data: Value,
        simulation_time: SimulationTime,
    ) {
        // Test that the constructor errors if thermal mass is None for a radiator type
        let emitters = [WetEmitterInput::Radiator {
            length_based_fields: LengthBasedRadiatorFields::NoLength {
                constant: 0.08,
                thermal_mass: None,
            },
            exponent: 1.2,
            frac_convective: 0.4,
        }];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_err());

        // Test that the constructor throws when some radiators specify thermal_mass but
        // others don't and no top-level thermal_mass is provided to cover the gap
        let emitters_partial_mass = [
            WetEmitterInput::Radiator {
                length_based_fields: LengthBasedRadiatorFields::NoLength {
                    constant: 0.08,
                    thermal_mass: Some(0.14),
                },
                exponent: 1.2,
                frac_convective: 0.4,
            },
            WetEmitterInput::Radiator {
                length_based_fields: LengthBasedRadiatorFields::NoLength {
                    constant: 0.08,
                    thermal_mass: None,
                },
                exponent: 1.2,
                frac_convective: 0.4,
            },
        ];
        assert!(Emitters::new(
            None,
            &emitters_partial_mass,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_err());

        // Test that the thermal mass can be None for a UFH type
        let emitters = [WetEmitterInput::Ufh {
            equivalent_specific_thermal_mass: 0.,
            system_performance_factor: 1.,
            emitter_floor_area: 1.,
            frac_convective: 0.4,
        }];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_ok());

        // Test that fan coil can be created with given data
        let emitters = [WetEmitterInput::Fancoil {
            n_units: 0,
            frac_convective: 0.4,
            fancoil_test_data: serde_json::from_value(fancoil_test_data.clone()).unwrap(),
        }];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_ok());

        // checks for no fancoil test data or no frac_convective in Python unneeded here as enforced by Rust types

        // Test that the constructor errors if emitter_floor_area is above the zone floor area
        let emitters = [WetEmitterInput::Ufh {
            equivalent_specific_thermal_mass: 0.,
            system_performance_factor: 1.,
            emitter_floor_area: 100.,
            frac_convective: 0.4,
        }];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_err());

        // Test that the constructor errors if there is more than one fancoil
        let emitters = [
            WetEmitterInput::Fancoil {
                n_units: 1,
                frac_convective: 0.4,
                fancoil_test_data: serde_json::from_value(fancoil_test_data.clone()).unwrap(),
            },
            WetEmitterInput::Fancoil {
                n_units: 1,
                frac_convective: 0.4,
                fancoil_test_data: serde_json::from_value(fancoil_test_data).unwrap(),
            },
        ];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_err());

        // Test that the constructor doesn't error if there is more than one UFH
        let emitters = [
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 0.,
                system_performance_factor: 1.,
                emitter_floor_area: 1.,
                frac_convective: 0.4,
            },
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 0.,
                system_performance_factor: 1.,
                emitter_floor_area: 1.,
                frac_convective: 0.4,
            },
        ];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_ok());

        // Test that radiator with thermal_mass_per_m works when system thermal_mass is None
        let emitters = [WetEmitterInput::Radiator {
            length_based_fields: LengthBasedRadiatorFields::HasLength {
                length: 2.0,
                constant_fields: ConstantFields::Absolute { constant: 0.08 },
                thermal_mass_fields: ThermalMassFields {
                    thermal_mass_per_m: Some(0.5),
                    thermal_mass: None,
                },
            },
            exponent: 1.2,
            frac_convective: 0.4,
        }];
        assert!(Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .is_ok());
    }

    #[fixture]
    fn cold_emitter(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        struct MockZone;

        impl SimpleZone for MockZone {
            fn temp_internal_air(&self) -> f64 {
                25.0
            }

            fn area(&self) -> f64 {
                80.0
            }
        }

        #[fixture]
        fn zone() -> Arc<dyn SimpleZone> {
            Arc::new(MockZone)
        }
        let mock_zone = Arc::new(MockZone);

        return Emitters::new(
            Some(0.14),
            &[WetEmitterInput::Radiator {
                exponent: 1.2,
                frac_convective: 0.4,
                length_based_fields: LengthBasedRadiatorFields::NoLength {
                    constant: 0.08,
                    thermal_mass: None,
                },
            }],
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source.clone())),
            mock_zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            10.0,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();
    }

    /// Coasting minimum output is negative when the emitter is below the room.
    ///
    /// An emitter colder than the room absorbs heat as it warms towards the room
    /// temperature, so its minimum (coasting) output is negative.
    #[rstest]
    fn test_energy_output_min_below_room_temperature(
        cold_emitter: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        // 0.14 kWh/K thermal mass * (10 - 25) K = -2.1 kWh absorbed warming to room
        assert_relative_eq!(
            cold_emitter
                .energy_output_min(simulation_time_iterator.current_iteration())
                .unwrap(),
            -2.1,
            epsilon = 1e-7
        );
    }

    /// Heat source engages for a target above the negative coasting minimum.
    ///
    /// When the emitter is below the room temperature its coasting minimum output
    /// is negative. A target net output above that minimum but still at or below
    /// zero must be met by running the heat source to warm the emitter towards
    /// the room temperature, supplying the increment required, rather than
    /// coasting and absorbing the full minimum output.
    #[rstest]
    fn test_demand_energy_flow_return_engages_heat_source_below_room_temp(
        cold_emitter: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let energy_output_min = cold_emitter
            .energy_output_min(simulation_time_iterator.current_iteration())
            .unwrap();
        assert_relative_eq!(energy_output_min, -2.1, epsilon = 1e-7);

        // Target net output of -1.05 kWh lies between the coasting minimum
        // (-2.1 kWh) and zero. Warming the emitter from 10 °C to the 25 °C room
        // requires 0.14 * (25 - 10) = 2.1 kWh; the heat source supplies 1.05 kWh
        // of this and the remaining 1.05 kWh is drawn from the room, giving a net
        // released output of -1.05 kWh.

        let (released, req_from_source) = cold_emitter
            .demand_energy_flow_return(
                -1.05,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(false),
                Some(false),
                None,
                energy_output_min,
            )
            .unwrap();
        assert_relative_eq!(released, -1.05, epsilon = 1e-7);
        assert_relative_eq!(req_from_source, 1.05, epsilon = 1e-7);

        // A target at the coasting minimum coasts: no heat source input and the
        // full minimum output is absorbed.
        let (released, req_from_source) = cold_emitter
            .demand_energy_flow_return(
                -2.1,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(false),
                Some(false),
                None,
                energy_output_min,
            )
            .unwrap();
        assert_relative_eq!(released, -2.1, epsilon = 1e-7);
        assert_relative_eq!(req_from_source, 0., epsilon = 1e-7);

        // With a zero threshold the same negative target coasts: any target at or
        // below zero is treated as coasting, so the full minimum output is absorbed
        // and no heat source input is required.
        let (released, req_from_source) = cold_emitter
            .demand_energy_flow_return(
                -1.5,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(false),
                Some(false),
                None,
                0.,
            )
            .unwrap();
        assert_relative_eq!(released, -2.1, epsilon = 1e-7);
        assert_relative_eq!(req_from_source, 0., epsilon = 1e-7);
    }

    #[fixture]
    /// Create a radiator emitter initialised above the room temperature.
    ///
    /// The room is held at 10 °C and the emitter is initialised at 20 °C, so the
    /// emitter sheds its stored heat as it cools towards the room temperature,
    /// giving a positive coasting minimum output.
    fn warm_emitter(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        struct MockZone;

        impl SimpleZone for MockZone {
            fn temp_internal_air(&self) -> f64 {
                10.
            }

            fn area(&self) -> f64 {
                80.0
            }
        }

        #[fixture]
        fn zone() -> Arc<dyn SimpleZone> {
            Arc::new(MockZone)
        }
        let mock_zone = Arc::new(MockZone);

        return Emitters::new(
            Some(0.14),
            &[WetEmitterInput::Radiator {
                exponent: 1.2,
                frac_convective: 0.4,
                length_based_fields: LengthBasedRadiatorFields::NoLength {
                    constant: 0.08,
                    thermal_mass: None,
                },
            }],
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::new(RwLock::new(heat_source.clone())),
            mock_zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();
    }

    /// An emitter warmer than the room coasts when asked for at most its minimum.
    ///
    /// When the emitter is above the room temperature its coasting minimum output
    /// is positive: it sheds stored heat to the zone with the heat source off. A
    /// requested output at or below this minimum is already met by coasting, so
    /// the heat source stays off and the full minimum output is released - the
    /// emitter cannot shed less than its passive cooldown. Only a request above
    /// the minimum engages the heat source to supply the increment.
    #[rstest]
    fn test_demand_energy_flow_return_coasts_below_positive_minimum(
        simulation_time_iterator: SimulationTimeIterator,
        warm_emitter: Emitters,
    ) {
        let energy_output_min = warm_emitter
            .energy_output_min(simulation_time_iterator.current_iteration())
            .unwrap();
        // Emitter at 20 °C cooling towards the 10 °C room over the timestep.
        assert_relative_eq!(energy_output_min, 0.2780866841016483, epsilon = 1e-7);

        // A request equal to the coasting minimum coasts: no heat source input and
        // the full minimum output is released.
        let (released_floor, req_floor) = warm_emitter
            .demand_energy_flow_return(
                energy_output_min,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(false),
                Some(false),
                None,
                energy_output_min,
            )
            .unwrap();
        assert_relative_eq!(released_floor, 0.2780866841016483, epsilon = 1e-7);
        assert_relative_eq!(req_floor, 0.0, epsilon = 1e-7);

        // A positive request below the coasting minimum also coasts: the emitter
        // cannot shed less than its passive cooldown, so the heat source stays off
        // and the full minimum output is still released.
        let (released_below, req_below) = warm_emitter
            .demand_energy_flow_return(
                0.1,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(false),
                Some(false),
                None,
                energy_output_min,
            )
            .unwrap();
        assert_relative_eq!(released_below, 0.2780866841016483, epsilon = 1e-7);
        assert_relative_eq!(req_below, 0.0, epsilon = 1e-7);

        // A request above the coasting minimum engages the heat source to supply
        // the increment above the passive cooldown.
        let (_, req_above) = warm_emitter
            .demand_energy_flow_return(
                1.0,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(false),
                Some(false),
                None,
                energy_output_min,
            )
            .unwrap();
        assert!(req_above > 0.0);
    }

    #[rstest]
    fn test_temp_setpnt(simulation_time_iterator: SimulationTimeIterator, fancoil: Emitters) {
        for step in simulation_time_iterator {
            assert_relative_eq!(fancoil.temp_setpnt(step).unwrap(), 20., epsilon = 1e-5);
        }
    }

    #[rstest]
    fn test_in_required_period(
        simulation_time_iterator: SimulationTimeIterator,
        fancoil: Emitters,
    ) {
        for step in simulation_time_iterator {
            assert!(fancoil.in_required_period(step).unwrap());
        }
    }

    #[rstest]
    fn test_frac_convective_fancoil(
        mut simulation_time_iterator: SimulationTimeIterator,
        fancoil: Emitters,
    ) {
        assert_relative_eq!(
            fancoil.frac_convective(simulation_time_iterator.next().unwrap()),
            0.4,
            epsilon = 1e-5
        );
    }

    #[rstest]
    fn test_frac_convective_others(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        mut simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 1.,
                system_performance_factor: 1.,
                emitter_floor_area: 1.,
                frac_convective: 0.4,
            },
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 1.,
                system_performance_factor: 1.,
                emitter_floor_area: 2.,
                frac_convective: 0.6,
            },
        ];
        let emitter = Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time_iterator.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();

        assert_relative_eq!(
            emitter.frac_convective(simulation_time_iterator.next().unwrap()),
            0.5333333333333333,
            epsilon = 1e-5
        );
    }

    #[rstest]
    fn test_power_output_emitter_weight_above_temp(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        mut simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 1.,
                system_performance_factor: 1.,
                emitter_floor_area: 1.,
                frac_convective: 0.4,
            },
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 1.,
                system_performance_factor: 1.,
                emitter_floor_area: 3.,
                frac_convective: 0.6,
            },
        ];
        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassI,
            min_outdoor_temp: Some(10.),
            max_outdoor_temp: Some(15.),
            min_flow_temp: Some(30.),
        };
        let emitter = Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            60.0,
            20.,
            simulation_time_iterator.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();

        let power_output_emitter_weight =
            emitter.power_output_emitter_weight(simulation_time_iterator.next().unwrap());
        assert_relative_eq!(power_output_emitter_weight[0], 0.25, epsilon = 1e-5);
        assert_relative_eq!(power_output_emitter_weight[1], 0.75, epsilon = 1e-5);
    }

    #[rstest]
    fn test_power_output_emitter_weight_below_temp(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        mut simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 1.,
                system_performance_factor: 1.,
                emitter_floor_area: 1.,
                frac_convective: 0.4,
            },
            WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 1.,
                system_performance_factor: 1.,
                emitter_floor_area: 3.,
                frac_convective: 0.6,
            },
        ];
        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassI,
            min_outdoor_temp: Some(10.),
            max_outdoor_temp: Some(15.),
            min_flow_temp: Some(30.),
        };
        let emitter = Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            10.,
            20.,
            simulation_time_iterator.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();

        assert_eq!(
            emitter.power_output_emitter_weight(simulation_time_iterator.next().unwrap()),
            vec![0.5, 0.5]
        );
    }

    #[rstest]
    fn test_temp_flow_return_high_flow_temp(
        fancoil_test_data: Value,
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        mut simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [WetEmitterInput::Fancoil {
            n_units: 1,
            frac_convective: 0.,
            fancoil_test_data: serde_json::from_value(fancoil_test_data).unwrap(),
        }];
        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassI,
            min_outdoor_temp: Default::default(),
            max_outdoor_temp: Default::default(),
            min_flow_temp: Default::default(),
        };
        let emitter = Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source.clone())),
            zone.clone(),
            Arc::new(external_conditions.clone()),
            ecodesign_controller,
            80.,
            20.,
            simulation_time_iterator.total_steps(),
            None,
            Some(true),
            None,
        )
        .unwrap();

        assert_relative_eq!(
            emitter
                .temp_flow_return(simulation_time_iterator.next().unwrap())
                .1,
            60.,
            epsilon = 1e-5
        );
    }

    #[rstest]
    fn test_demand_energy(simulation_time_iterator: SimulationTimeIterator, emitters: Emitters) {
        let emitters = Arc::new(emitters);
        let energy_demand_list = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0];
        let mut energy_demand = 0.0;

        for (t_idx, t_it) in simulation_time_iterator.enumerate() {
            energy_demand += energy_demand_list[t_idx];

            let energy_provided =
                Emitters::demand_energy(emitters.clone(), energy_demand, t_it).unwrap();
            energy_demand -= energy_provided;

            assert_relative_eq!(
                energy_provided,
                [
                    0.2653455026425582,
                    0.8220668279394978,
                    0.9930585230650698,
                    0.9930585230650698,
                    0.8968537869744039,
                    0.8741640483161602,
                    0.8741640483161602,
                    0.7491924984261082,
                ][t_idx],
                max_relative = EIGHT_DECIMAL_PLACES
            );

            assert_relative_eq!(
                emitters.temp_emitter_prev(),
                [
                    35.951417432079616,
                    45.833333333333336,
                    45.833333333333336,
                    45.833333333333336,
                    43.22916666666667,
                    43.22916666666667,
                    43.22916666666667,
                    37.88127852847367
                ][t_idx],
                max_relative = EIGHT_DECIMAL_PLACES
            )
        }
    }

    #[fixture]
    fn emitters_with_different_outdoor_temp(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        simulation_time: SimulationTime,
    ) -> Emitters {
        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassII,
            min_outdoor_temp: Some(10.),
            max_outdoor_temp: Some(15.),
            min_flow_temp: Some(30.),
        };

        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        )
    }

    #[fixture]
    fn emitters_with_different_control_class(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        simulation_time: SimulationTime,
    ) -> Emitters {
        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassIV,
            min_outdoor_temp: Some(-4.),
            max_outdoor_temp: Some(20.),
            min_flow_temp: Some(30.),
        };

        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        )
    }

    #[rstest]
    fn test_demand_energy_fancoil(
        fancoil: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let fancoil = Arc::new(fancoil);
        let energy_demand_list = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0];
        let mut energy_demand = 0.0;
        for (t_idx, t_it) in simulation_time_iterator.enumerate() {
            energy_demand += energy_demand_list[t_idx];
            let energy_provided =
                Emitters::demand_energy(fancoil.clone(), energy_demand, t_it).unwrap();
            energy_demand -= energy_provided;
            assert_relative_eq!(
                energy_provided,
                [
                    0.44410447686163224,
                    0.44410447686163224,
                    0.44410447686163224,
                    0.44410447686163224,
                    0.38823264591676754,
                    0.38823264591676754,
                    0.38823264591676754,
                    0.38823264591676754,
                ][t_idx],
                max_relative = EIGHT_DECIMAL_PLACES
            );
            assert_eq!(
                fancoil.temp_emitter_prev(),
                [20.0, 20.0, 20.0, 20.0, 20.0, 20.0, 20.0, 20.0][t_idx],
            )
        }
    }

    /// Test flow and return temperature based on ecodesign control class
    #[rstest]
    fn test_temp_flow_return(
        emitters: Emitters,
        emitters_with_different_outdoor_temp: Emitters,
        emitters_with_different_control_class: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let (flow_temp, return_temp) =
            emitters.temp_flow_return(simulation_time_iterator.current_iteration());

        assert_relative_eq!(flow_temp, 50.8333, max_relative = 1e-2);
        assert_relative_eq!(return_temp, 43.5714, max_relative = 1e-2);

        // Test with different outdoor temp
        let (flow_temp, return_temp) = emitters_with_different_outdoor_temp
            .temp_flow_return(simulation_time_iterator.current_iteration());

        assert_relative_eq!(flow_temp, 55., max_relative = 1e-2);
        assert_relative_eq!(return_temp, 47.1428, max_relative = 1e-2);

        // Test with different control class
        let (flow_temp, return_temp) = emitters_with_different_control_class
            .temp_flow_return(simulation_time_iterator.current_iteration());

        assert_relative_eq!(flow_temp, 55.);
        assert_relative_eq!(
            return_temp,
            47.14285714,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    // test_temp_flow_return_invalid_value test not copied across from Python
    // as the compile-time checks cover the invalid value case

    /// Test emitter output at given emitter and room temp
    #[rstest]
    fn test_power_output_emitter(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        simulation_time: SimulationTime,
    ) {
        let wet_emitters: Vec<WetEmitterInput> = serde_json::from_value(json!([
            {
                "wet_emitter_type": "radiator",
                "c": 0.08,
                "n": 1.2,
                "frac_convective": 0.4,
            },
        ]))
        .unwrap();

        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassII,
            min_outdoor_temp: Some(-4.),
            max_outdoor_temp: Some(20.),
            min_flow_temp: Some(30.),
        };

        let emitters = Emitters::new(
            Some(0.14),
            &wet_emitters,
            &[],
            10.0,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.),
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time.total_steps(),
            None,
            false.into(),
            None,
        )
        .unwrap();

        let temp_emitter = 15.;
        let temp_rm = 10.;

        let result = emitters.power_output_emitter(temp_emitter, temp_rm);

        assert_relative_eq!(result, 0.55189186, max_relative = EIGHT_DECIMAL_PLACES);
    }

    #[fixture]
    fn emitter_ufh(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        simulation_time: SimulationTime,
    ) -> Emitters {
        let thermal_mass = 0.14;
        let temp_diff_emit_dsgn = 10.0;
        let ecodesign_controller = EcoDesignController {
            ecodesign_control_class: EcoDesignControllerClass::ClassII,
            min_outdoor_temp: Some(-4.),
            max_outdoor_temp: Some(20.),
            min_flow_temp: Some(30.),
        };

        let emitters = vec![serde_json::from_value(json!({
            "wet_emitter_type": "ufh",
            "equivalent_specific_thermal_mass": 80,
            "system_performance_factor": 5,
            "emitter_floor_area": 80.0,
            "frac_convective": 0.43
        }))
        .unwrap()];

        Emitters::new(
            thermal_mass.into(),
            &emitters,
            &[], // pipework for now - replace!!
            temp_diff_emit_dsgn,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.0),
            Arc::from(RwLock::from(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.0,
            20., // default value for now - replace!!
            simulation_time.total_steps(),
            None,
            None,
            None,
        )
        .unwrap()
    }

    #[rstest]
    fn test_power_output_emitter_ufh(emitter_ufh: Emitters) {
        let temp_emitter = 15.;
        let temp_rm = 10.;
        assert_eq!(emitter_ufh.power_output_emitter(temp_emitter, temp_rm), 2.0);
    }

    /// Test emitter temperature that gives required power output at given room temp
    #[rstest]
    fn test_temp_emitter_req(emitters: Emitters) {
        let power_emitter_req = 0.22;
        let temp_rm = 2.0;

        let result = emitters
            .temp_emitter_req(power_emitter_req, temp_rm)
            .unwrap();

        assert_relative_eq!(
            result,
            4.3179652462910205,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    // Python test_func_temp_emitter_change_rate is unnecessary

    #[rstest]
    fn test_temp_emitter(emitters: Emitters) {
        // Test function calculates emitter temperature after specified time with specified power input
        // Check None conditions  are invoked

        // fetch out thermal_mass to pass explicitly - it is expected to be available here
        let thermal_mass = if let ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass) =
            emitters.thermal_mass
        {
            thermal_mass
        } else {
            panic!("thermal_mass is not available")
        };

        let (temp_emitter, time_temp_diff_max_reached) = emitters
            .temp_emitter(0., 2., 5., 10., 0.2, None, thermal_mass)
            .unwrap();

        assert_relative_eq!(
            temp_emitter,
            7.85528119911919,
            max_relative = EIGHT_DECIMAL_PLACES
        );
        assert!(time_temp_diff_max_reached.is_none());

        let (temp_emitter, time_temp_diff_max_reached) = emitters
            .temp_emitter(0., 2., 70., 10., 0.2, Some(25.), thermal_mass)
            .unwrap();
        assert_relative_eq!(temp_emitter, 25., max_relative = EIGHT_DECIMAL_PLACES);

        assert_relative_eq!(
            time_temp_diff_max_reached.unwrap(),
            1.2964605622321956,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    fn test_format_fancoil_manufacturer_data() {
        let test_data: FancoilTestData = serde_json::from_value(json!({
            "fan_speed_data": [
                {"temperature_diff": 80.0, "power_output": [2.7, 3.6, 5, 5.3, 6.2, 7.4]},
                {"temperature_diff": 70.0, "power_output": [2.3, 3.1, 4.2, 4.5, 5.3, 6.3]}
            ],
            "fan_power_W": [15, 19, 25, 33, 43, 56]
        }))
        .unwrap();

        let (fc_temperature_data, fc_fan_power_data) =
            Emitters::format_fancoil_manufacturer_data(&test_data).unwrap();

        let expected_temperature = vec![
            vec![80.0, 2.7, 3.6, 5.0, 5.3, 6.2, 7.4],
            vec![70.0, 2.3, 3.1, 4.2, 4.5, 5.3, 6.3],
        ];

        let expected_fan_power: Vec<StringOrNumber> = vec![
            "Fan power (W)".into(),
            15f64.into(),
            19f64.into(),
            25f64.into(),
            33f64.into(),
            43f64.into(),
            56f64.into(),
        ];

        assert_eq!(fc_temperature_data, expected_temperature);

        assert_eq!(fc_fan_power_data, expected_fan_power);

        // Test the function errors if the fan_speeds list differ in length
        let test_data_invalid: FancoilTestData = serde_json::from_value(json!({
            "fan_speed_data": [
                {"temperature_diff": 80.0, "power_output": [2, 4, 6, 8, 9, 11]},
                {"temperature_diff": 70.0, "power_output": [2, 4, 6, 8, 9]}
            ],
            "fan_power_W": [15, 19, 25, 33, 43, 56]
        }))
        .unwrap();

        assert!(Emitters::format_fancoil_manufacturer_data(&test_data_invalid).is_err());

        // Test the function errors if fan_power_W list differs in length
        let test_data_invalid: FancoilTestData = serde_json::from_value(json!({
            "fan_speed_data": [
                {"temperature_diff": 80.0, "power_output": [2, 4, 6, 8, 9]},
                {"temperature_diff": 70.0, "power_output": [2, 4, 6, 8, 9]},
            ],
            "fan_power_W": [15, 19, 25, 33, 43, 56],
        }))
        .unwrap();

        assert!(Emitters::format_fancoil_manufacturer_data(&test_data_invalid).is_err());
    }

    /// Test that the results of fancoil_output are correct for a 0 temperature diff
    #[rstest]
    fn test_fancoil_output_zero_power(emitters: Emitters) {
        let data = (
            &[vec![0., 0., 0.]],
            &[
                StringOrNumber::String("Fan power (W)".into()),
                (15.).into(),
                (19.).into(),
            ],
        );

        let (actual_output, fan_power_value, fraction_timestep_running) =
            emitters.fancoil_output(5., data.0, data.1, 12.);

        assert_eq!(actual_output, 0.);
        assert_eq!(fan_power_value, 0.);
        assert_eq!(fraction_timestep_running, 1.);
    }

    #[rstest]
    fn test_energy_required_from_heat_source(
        simulation_time_iterator: SimulationTimeIterator,
        emitters: Emitters,
    ) {
        let temp_flow_target = 30.0;
        let energy_demand_list = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0];
        let mut energy_demand = 0.0;
        let timestep = 1.0;
        let temp_rm_prev = 10.0;

        for (t_idx, t_it) in simulation_time_iterator.enumerate() {
            energy_demand += energy_demand_list[t_idx];
            let power_emitter_req = energy_demand / timestep;
            let temp_emitter_req = emitters
                .temp_emitter_req(power_emitter_req, temp_rm_prev)
                .unwrap();

            let (energy_req, temp_emitter_max_is_final_temp, _) = emitters
                .energy_required_from_heat_source(
                    energy_demand,
                    0.,
                    timestep,
                    temp_rm_prev,
                    emitters.temp_emitter_prev(),
                    temp_emitter_req,
                    25.,
                    30.,
                    temp_flow_target,
                    t_it,
                )
                .unwrap();

            assert_relative_eq!(
                energy_req,
                [
                    0.7457780407382995,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                ][t_idx],
                max_relative = EIGHT_DECIMAL_PLACES
            );

            assert_eq!(
                temp_emitter_max_is_final_temp,
                [false, false, true, true, true, true, true, true][t_idx]
            );
        }
    }

    #[rstest]
    /// Test that a required emitter temperature equal to the maximum counts as reaching it,
    /// so the emitters finish the timestep at their maximum temperature.
    fn test_energy_required_from_heat_source_temp_emitter_req_equal_to_max(
        mut simulation_time_iterator: SimulationTimeIterator,
        emitters: Emitters,
    ) {
        let (energy_req, temp_emitter_max_is_final_temp, _) = emitters
            .energy_required_from_heat_source(
                5.0,
                0.,
                1.0,
                10.0,
                emitters.temp_emitter_prev.load(Ordering::SeqCst),
                25.0,
                25.0,
                30.,
                30.,
                simulation_time_iterator.next().unwrap(),
            )
            .unwrap();

        assert!(temp_emitter_max_is_final_temp);

        // The 2.5 kWh heat source lifts the emitters to 25 °C within the hour and then holds them
        // there, so the energy required is capped below the 5 kWh demand, at the same value
        // test_energy_required_from_heat_source reaches once its emitters hit the maximum
        assert_relative_eq!(energy_req, 2.4627899136391274, max_relative = 1e-8);
    }

    #[fixture]
    fn emitters_with_buffer_tank(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            Some(true),
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        )
    }

    #[rstest]
    fn test_energy_required_from_heat_source_with_buffer_tank(
        simulation_time_iterator: SimulationTimeIterator,
        emitters_with_buffer_tank: Emitters,
    ) {
        let energy_demand_list = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let temp_flow_target = 30.0;

        let mut energy_demand = 0.0;
        let timestep = 1.0;
        let temp_rm_prev = 10.0;
        let emitters = emitters_with_buffer_tank;

        for (t_idx, t_it) in simulation_time_iterator.enumerate() {
            energy_demand += energy_demand_list[t_idx];
            let power_emitter_req = energy_demand / timestep;
            let temp_emitter_req = emitters
                .temp_emitter_req(power_emitter_req, temp_rm_prev)
                .unwrap();

            let (energy_req, temp_emitter_max_is_final_temp, emitters_data_for_buffer_tank) =
                emitters
                    .energy_required_from_heat_source(
                        energy_demand,
                        0.,
                        timestep,
                        temp_rm_prev,
                        emitters.temp_emitter_prev(),
                        temp_emitter_req,
                        25.,
                        30.,
                        temp_flow_target,
                        t_it,
                    )
                    .unwrap();

            assert_relative_eq!(
                energy_req,
                [
                    0.7457780407382995,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                    2.4627899136391274,
                ][t_idx],
                max_relative = EIGHT_DECIMAL_PLACES
            );

            assert_eq!(
                temp_emitter_max_is_final_temp,
                [false, false, true, true, true, true, true, true][t_idx]
            );

            assert_relative_eq!(
                emitters_data_for_buffer_tank
                    .unwrap()
                    .data
                    .power_req_from_buffer_tank,
                [
                    0.7457780407382995,
                    2.642140030432491,
                    4.463313771204879,
                    6.239178323597834,
                    7.983003024859063,
                    9.702252941082214,
                    11.401689338957867,
                    13.084599772694327,
                ][t_idx],
                max_relative = EIGHT_DECIMAL_PLACES
            )
        }
    }

    #[rstest]
    fn test_energy_required_from_heat_source_with_buffer_tank_no_time_remaining(
        simulation_time_iterator: SimulationTimeIterator,
        emitters_with_buffer_tank: Emitters,
    ) {
        let temp_flow_target = 30.0;
        let energy_demand_list = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let mut energy_demand = 0.0;
        let timestep = 1.0;
        let temp_rm_prev = 10.0;
        let emitters = emitters_with_buffer_tank;

        for (t_idx, t_it) in simulation_time_iterator.enumerate() {
            energy_demand += energy_demand_list[t_idx];
            let power_emitter_req = energy_demand / timestep;
            let temp_emitter_req = emitters
                .temp_emitter_req(power_emitter_req, temp_rm_prev)
                .unwrap();

            let (energy_req, temp_emitter_max_is_final_temp, emitters_data_for_buffer_tank) =
                emitters
                    .energy_required_from_heat_source(
                        energy_demand,
                        1.,
                        timestep,
                        temp_rm_prev,
                        emitters.temp_emitter_prev(),
                        temp_emitter_req,
                        25.,
                        30.,
                        temp_flow_target,
                        t_it,
                    )
                    .unwrap();

            assert_eq!(energy_req, 0.);

            assert!(!temp_emitter_max_is_final_temp);

            assert_eq!(
                emitters_data_for_buffer_tank
                    .unwrap()
                    .data
                    .power_req_from_buffer_tank,
                0.
            )
        }
    }

    // Python has a test_running_time_throughput_factor which we've not ported for now as it relies
    // on mocking - it is also now commented out

    #[fixture]
    fn zone_for_energy_output_min() -> Arc<dyn SimpleZone> {
        Arc::from(EnergyOutputMinZone)
    }

    struct EnergyOutputMinZone;

    impl SimpleZone for EnergyOutputMinZone {
        fn temp_internal_air(&self) -> f64 {
            10.0
        }

        fn area(&self) -> f64 {
            80.
        }
    }

    #[fixture]
    fn emitters_for_energy_output_min(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(0.14),
            Some(vec![]),
            Some(json!([{
                "wet_emitter_type": "radiator",
                "c": 0.08,
                "n": 1.2,
                "frac_convective": 0.4,
            }])),
        )
    }

    #[rstest]
    fn test_energy_output_min(
        mut emitters_for_energy_output_min: Emitters,
        zone_for_energy_output_min: Arc<dyn SimpleZone>,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        emitters_for_energy_output_min.zone = zone_for_energy_output_min;

        assert_relative_eq!(
            emitters_for_energy_output_min
                .energy_output_min(simulation_time_iterator.current_iteration())
                .unwrap(),
            0.2780866841016483,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    // skip test_calc_emitter_cooldown_exception as it requires function mocking and it doesn't provide much value

    #[fixture]
    fn emitters_with_flow_rate_above_max(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            Some(true),
            Some((
                0.01 * SECONDS_PER_MINUTE as f64,
                0.02 * SECONDS_PER_MINUTE as f64,
            )), // value is divided by 60 on way in through Emitters::new
            None,
            None,
            None,
            None,
            None,
            None,
        )
    }

    #[rstest]
    fn test_return_temp_from_flow_rate_above_max(
        emitters_with_flow_rate_above_max: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = Arc::new(emitters_with_flow_rate_above_max);
        let (temp_return_target, blended_temp_flow_target, flow_rate_m3s) =
            Emitters::return_temp_from_flow_rate(
                emitters,
                3.,
                50.,
                30.,
                simulation_time_iterator.current_iteration(),
                0.,
            )
            .unwrap();

        assert_relative_eq!(temp_return_target, 37.316179275512695);
        assert_eq!(blended_temp_flow_target, 50.);
        assert_relative_eq!(flow_rate_m3s, 0.00002);
    }

    #[fixture]
    fn emitters_with_non_variable_flow(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            Some(true),
            None,
            Some(false),
            Some(0.02 * SECONDS_PER_MINUTE as f64), // value passed is divided by 60 in Emitters::new
            None,
            None,
            None,
            None,
        )
    }

    #[rstest]
    fn test_return_temp_from_flow_rate_non_variable_flow(
        emitters_with_non_variable_flow: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = Arc::new(emitters_with_non_variable_flow);
        let (temp_return_target, blended_temp_flow_target, flow_rate_m3s) =
            Emitters::return_temp_from_flow_rate(
                emitters,
                3.,
                50.,
                30.,
                simulation_time_iterator.current_iteration(),
                0.,
            )
            .unwrap();

        assert_relative_eq!(temp_return_target, 37.316179275512695);
        assert_eq!(blended_temp_flow_target, 50.);
        assert_relative_eq!(flow_rate_m3s, 0.00002);
    }

    #[rstest]
    fn test_return_temp_from_flow_rate_non_variable_flow_no_energy(
        emitters_with_non_variable_flow: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = Arc::new(emitters_with_non_variable_flow);
        let (temp_return_target, blended_temp_flow_target, flow_rate_m3s) =
            Emitters::return_temp_from_flow_rate(
                emitters,
                0.,
                50.,
                30.,
                simulation_time_iterator.current_iteration(),
                0.,
            )
            .unwrap();

        assert_eq!(temp_return_target, 50.);
        assert_eq!(blended_temp_flow_target, 50.);
        assert_eq!(flow_rate_m3s, 0.);
    }

    #[fixture]
    fn emitters_with_flow_rate_recirculated(
        heat_source: SpaceHeatingService,
        external_conditions: ExternalConditions,
        zone: Arc<dyn SimpleZone>,
        ecodesign_controller: EcoDesignController,
        simulation_time: SimulationTime,
    ) -> Emitters {
        emitters_fixture(
            heat_source,
            external_conditions,
            zone,
            ecodesign_controller,
            simulation_time,
            None,
            Some(true),
            None,
            None,
            None,
            Some(0.5),
            None,
            None,
            None,
        )
    }

    #[rstest]
    fn test_return_temp_from_flow_rate_recirculated(
        emitters_with_flow_rate_recirculated: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = Arc::new(emitters_with_flow_rate_recirculated);
        let (temp_return_target, blended_temp_flow_target, flow_rate_m3s) =
            Emitters::return_temp_from_flow_rate(
                emitters,
                3.,
                50.,
                30.,
                simulation_time_iterator.current_iteration(),
                0.,
            )
            .unwrap();

        assert_relative_eq!(temp_return_target, 42.38971339502484);
        assert_relative_eq!(blended_temp_flow_target, 47.46323823928833);
        assert_relative_eq!(flow_rate_m3s, 0.00005);
    }

    #[rstest]
    #[should_panic]
    fn test_demand_energy_flow_return_no_progress(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let fancoil = Emitters::new(
            None,
            &[],
            &[],
            10.,
            true,
            Some(10.),
            Some(10.),
            Some(20.),
            Some(0.),
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time_iterator.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            Some(true),
        )
        .unwrap();

        // this should panic, though ideally this would be reflected in an error from the method
        assert!(fancoil
            .demand_energy_flow_return(
                -1.,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(true),
                Some(false),
                None,
                0.,
            )
            .is_err());
    }

    /// Test that the demand_energy_flow_return results are correct for zero demand
    #[rstest]
    fn test_demand_energy_flow_return_no_demand(
        fancoil_test_data: Value,
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [WetEmitterInput::Fancoil {
            n_units: 1,
            frac_convective: 0.4,
            fancoil_test_data: serde_json::from_value::<FancoilTestData>(fancoil_test_data)
                .unwrap(),
        }];

        let fancoil = Emitters::new(
            Some(10.),
            &emitters,
            &[],
            10.,
            true,
            Some(15.),
            Some(10.),
            Some(20.),
            Some(0.),
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time_iterator.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            Some(true),
            Some(true),
        )
        .unwrap();

        let (energy_released_from_emitters, energy_req_from_heat_source) = fancoil
            .demand_energy_flow_return(
                0.,
                50.,
                40.,
                simulation_time_iterator.current_iteration(),
                Some(true),
                Some(false),
                None,
                0.,
            )
            .unwrap();

        assert_eq!(energy_released_from_emitters, 0.);
        assert_eq!(energy_req_from_heat_source, 0.);

        let result = fancoil.output_emitter_results().unwrap()[0].clone();

        assert_eq!(
            result,
            Some(OutputEmitters {
                simulation_time_idx: 0,
                energy_demand: 0.0,
                temp_emitter_required: 45.,
                time_heating_start: 0.0,
                energy_provided_by_heat_source: 0.0,
                temp_emitter: "n/a".into(),
                temp_emitter_max: 45.0,
                energy_released_from_emitters: 0.0,
                temp_flow_target: 50.,
                temp_return_target: 40.,
                temp_emitter_max_is_final_temp: false,
                energy_required_from_heat_source: 0.0,
                fan_energy_kwh: 0.0,
            }),
        );
    }

    // skipping test_demand_energy_flow_return_with_buffer_tank as difficult to mock in Rust and doesn't provide much value
    // skipping test_demand_energy_flow as patching objects difficult to replicate in Rust
    // skipping test_update_return_temp_over_flow_target and test_update_return_temp_exception as globally mocking a specific function is difficult in Rust

    #[rstest]
    fn test_energy_output_min_fancoil(
        fancoil: Emitters,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        assert_eq!(
            fancoil
                .energy_output_min(simulation_time_iterator.current_iteration())
                .unwrap(),
            0.0
        );
    }

    #[rstest]
    fn test_init_pipework_with_fancoil(
        fancoil_test_data: Value,
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let emitters = [WetEmitterInput::Fancoil {
            n_units: 1,
            frac_convective: 0.4,
            fancoil_test_data: serde_json::from_value::<FancoilTestData>(fancoil_test_data)
                .unwrap(),
        }];

        let pipework = [WaterPipework {
            location: WaterPipeworkLocation::Internal,
            internal_diameter_mm: 25.,
            external_diameter_mm: 27.,
            length: 10.0,
            insulation_thermal_conductivity: 0.035,
            insulation_thickness_mm: 38.,
            surface_reflectivity: false,
            pipe_contents: PipeworkContents::Water,
        }];

        let emitter = Emitters::new(
            None,
            &emitters,
            &pipework,
            10.,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        // When fancoil is present, pipework should be added to pipework_list
        assert_eq!(emitter.pipework_list.len(), 1);
        assert!(emitter.fancoil.is_some());
    }

    #[rstest]
    fn test_init_pipework_with_radiator_insulated(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let emitters = [WetEmitterInput::Radiator {
            exponent: 1.2,
            frac_convective: 0.4,
            length_based_fields: LengthBasedRadiatorFields::NoLength {
                constant: 0.08,
                thermal_mass: None,
            },
        }];

        let pipework = [WaterPipework {
            location: WaterPipeworkLocation::Internal,
            internal_diameter_mm: 25.,
            external_diameter_mm: 27.,
            length: 10.,
            insulation_thermal_conductivity: 0.035,
            insulation_thickness_mm: 38.,
            surface_reflectivity: false,
            pipe_contents: PipeworkContents::Water,
        }];

        let emitter = Emitters::new(
            Some(0.14),
            &emitters,
            &pipework,
            10.,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        // there's a check in the Python that a message is printed out to stdout here - the Rust is never printing anything out to stdout

        assert_eq!(emitter.emitters.len(), 1); // Only the original radiator
    }

    #[rstest]
    fn test_init_pipework_with_radiator_uninsulated(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let emitters = [WetEmitterInput::Radiator {
            exponent: 1.2,
            frac_convective: 0.4,
            length_based_fields: LengthBasedRadiatorFields::NoLength {
                constant: 0.08,
                thermal_mass: None,
            },
        }];

        let pipework = [WaterPipework {
            location: WaterPipeworkLocation::Internal,
            internal_diameter_mm: 25.,
            external_diameter_mm: 27.,
            length: 10.,
            insulation_thermal_conductivity: 0.035,
            insulation_thickness_mm: 0., // Uninsulated pipework
            surface_reflectivity: false,
            pipe_contents: PipeworkContents::Water,
        }];

        let initial_thermal_mass = 0.14;

        let emitter = Emitters::new(
            Some(initial_thermal_mass),
            &emitters,
            &pipework,
            10.,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        assert_eq!(emitter.emitters.len(), 2); // Original radiator + pipework as radiator

        // Check that the new radiator has the correct properties
        let new_radiator = emitter.emitters[1].clone();
        assert!(matches!(*new_radiator, WetEmitter::Radiator { .. }));
        assert_eq!(
            if let WetEmitter::Radiator {
                frac_convective, ..
            } = *new_radiator
            {
                frac_convective
            } else {
                panic!("Expected radiator to be a WetEmitter::Radiator")
            },
            0.7
        );
        // checks in Python that there are c and n properties are redundant in Rust as type system ensures this

        // Check that thermal mass was increased
        let thermal_mass: f64 = if let ExcludingFancoilField::HasNonFancoilEmitters(thermal_mass) =
            emitter.thermal_mass
        {
            thermal_mass
        } else {
            panic!("Expected thermal mass to be available")
        };

        assert!(thermal_mass > initial_thermal_mass);
    }

    #[rstest]
    fn test_init_pipework_external_location(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let emitters = [WetEmitterInput::Radiator {
            exponent: 1.2,
            frac_convective: 0.4,
            length_based_fields: LengthBasedRadiatorFields::NoLength {
                constant: 0.08,
                thermal_mass: None,
            },
        }];

        let pipework = [WaterPipework {
            location: WaterPipeworkLocation::External,
            internal_diameter_mm: 25.,
            external_diameter_mm: 27.,
            length: 10.,
            insulation_thermal_conductivity: 0.035,
            insulation_thickness_mm: 0., // Uninsulated pipework
            surface_reflectivity: false,
            pipe_contents: PipeworkContents::Water,
        }];

        let emitter = Emitters::new(
            Some(0.14),
            &emitters,
            &pipework,
            10.,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        // Check that no new radiator was added for external pipework
        assert_eq!(emitter.emitters.len(), 1); // Only the original radiator
        assert!(emitter.pipework_list.is_empty());
    }

    /// Test processing multiple pipework entries with different configurations
    #[rstest]
    fn test_init_pipework_multiple_pipes(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let emitters = [WetEmitterInput::Radiator {
            exponent: 1.2,
            frac_convective: 0.4,
            length_based_fields: LengthBasedRadiatorFields::NoLength {
                constant: 0.08,
                thermal_mass: None,
            },
        }];

        let pipework = [
            WaterPipework {
                location: WaterPipeworkLocation::Internal,
                internal_diameter_mm: 25.,
                external_diameter_mm: 27.,
                length: 5.,
                insulation_thermal_conductivity: 0.035,
                insulation_thickness_mm: 0., // Uninsulated
                surface_reflectivity: false,
                pipe_contents: PipeworkContents::Water,
            },
            WaterPipework {
                location: WaterPipeworkLocation::Internal,
                internal_diameter_mm: 20.,
                external_diameter_mm: 22.,
                length: 3.,
                insulation_thermal_conductivity: 0.035,
                insulation_thickness_mm: 25., // Insulated
                surface_reflectivity: true,
                pipe_contents: PipeworkContents::Water,
            },
            WaterPipework {
                location: WaterPipeworkLocation::External,
                internal_diameter_mm: 30.,
                external_diameter_mm: 32.,
                length: 8.,
                insulation_thermal_conductivity: 0.035,
                insulation_thickness_mm: 0.,
                surface_reflectivity: false,
                pipe_contents: PipeworkContents::Water,
            },
        ];

        let emitter = Emitters::new(
            Some(0.14),
            &emitters,
            &pipework,
            10.,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        // Check that only uninsulated internal pipework was added as a radiator
        assert_eq!(emitter.emitters.len(), 2);
    }

    #[rstest]
    fn test_fancoil_pipework_heat_loss(
        fancoil_test_data: Value,
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [WetEmitterInput::Fancoil {
            n_units: 1,
            frac_convective: 0.4,
            fancoil_test_data: serde_json::from_value::<FancoilTestData>(fancoil_test_data)
                .unwrap(),
        }];

        let pipework = [
            WaterPipework {
                location: WaterPipeworkLocation::Internal,
                internal_diameter_mm: 25.,
                external_diameter_mm: 27.,
                length: 10.,
                insulation_thermal_conductivity: 0.035,
                insulation_thickness_mm: 0., // Uninsulated to ensure heat loss
                surface_reflectivity: false,
                pipe_contents: PipeworkContents::Water,
            },
            WaterPipework {
                location: WaterPipeworkLocation::Internal,
                internal_diameter_mm: 20.,
                external_diameter_mm: 22.,
                length: 5.,
                insulation_thermal_conductivity: 0.035,
                insulation_thickness_mm: 0., // Another uninsulated pipe
                surface_reflectivity: false,
                pipe_contents: PipeworkContents::Water,
            },
        ];

        let fancoil_system = Emitters::new(
            None,
            &emitters,
            &pipework,
            10.,
            true,
            None,
            Some(3.),
            Some(18.),
            Some(0.),
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.,
            20.,
            simulation_time_iterator.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        // Verify pipework was added to pipework_list
        assert_eq!(fancoil_system.pipework_list.len(), 2);

        // Test energy demand to trigger pipework heat loss calculation
        // This will execute the lines that calculate pw_heat_loss
        let energy_demand = 2.;
        let fancoil_system = Arc::new(fancoil_system);
        // Call demand_energy which should trigger the pipework heat loss calculation
        let energy_released = Emitters::demand_energy(
            fancoil_system,
            energy_demand,
            simulation_time_iterator.current_iteration(),
        )
        .unwrap();

        // Verify that energy was released (should be less than demand due to pipework losses)
        assert!(energy_released > 0.);
        assert!(energy_released < energy_demand);
    }

    #[rstest]
    fn test_fancoil_pipework_heat_loss_with_detailed_results(
        fancoil_test_data: Value,
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [WetEmitterInput::Fancoil {
            n_units: 2,
            frac_convective: 0.5,
            fancoil_test_data: serde_json::from_value::<FancoilTestData>(fancoil_test_data)
                .unwrap(),
        }];

        let pipework = [WaterPipework {
            location: WaterPipeworkLocation::Internal,
            internal_diameter_mm: 30.,
            external_diameter_mm: 32.,
            length: 20.,
            insulation_thermal_conductivity: 0.040,
            insulation_thickness_mm: 10., // some insulation
            surface_reflectivity: true,
            pipe_contents: PipeworkContents::Water,
        }];

        let fancoil_system = Arc::new(
            Emitters::new(
                None,
                &emitters,
                &pipework,
                10.,
                true,
                None,
                Some(3.),
                Some(18.),
                Some(0.),
                Arc::new(RwLock::new(heat_source)),
                zone,
                external_conditions.into(),
                ecodesign_controller,
                55.,
                20.,
                simulation_time_iterator.total_steps(),
                Some(Arc::new(energy_supply_conn)),
                Some(true),
                None,
            )
            .unwrap(),
        );

        // Set up test conditions
        let energy_demand_list = [1.5, 2.0, 1.0, 0.5];

        for (t_idx, t_it) in simulation_time_iterator.enumerate() {
            if t_idx < energy_demand_list.len() {
                let energy_demand = energy_demand_list[t_idx];

                // Call demand_energy to trigger pipework heat loss calculation
                let energy_released =
                    Emitters::demand_energy(fancoil_system.clone(), energy_demand, t_it).unwrap();

                // Verify energy was processed
                assert!(energy_released > 0.);
            }
        }

        // check that detailed results were recorded
        if let Some(detailed_results) = fancoil_system.output_emitter_results() {
            assert!(!detailed_results.is_empty());
        } else {
            panic!("Expected detailed results to be recorded")
        }
    }

    #[rstest]
    fn test_total_emitter_floor_area_no_emitter(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
        fancoil_test_data: Value,
    ) {
        let pipework: [WaterPipework; 0] = [];

        let fancoil_system = Arc::new(
            Emitters::new(
                None,
                &[WetEmitterInput::Fancoil {
                    n_units: 0,
                    frac_convective: 0.0,
                    fancoil_test_data: serde_json::from_value(fancoil_test_data).unwrap(),
                }],
                &pipework,
                10.,
                true,
                None,
                Some(3.),
                Some(18.),
                Some(0.),
                Arc::new(RwLock::new(heat_source)),
                zone,
                external_conditions.into(),
                ecodesign_controller,
                55.,
                20.,
                simulation_time_iterator.total_steps(),
                Some(Arc::new(energy_supply_conn)),
                Some(true),
                None,
            )
            .unwrap(),
        );

        assert_eq!(fancoil_system.total_emitter_floor_area(), 0.);
    }

    #[rstest]
    fn test_total_emitter_floor_area_ufh(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let emitters = [WetEmitterInput::Ufh {
            equivalent_specific_thermal_mass: 0.,
            system_performance_factor: 1.,
            emitter_floor_area: 2.5,
            frac_convective: 0.4,
        }];
        let pipework: [WaterPipework; 0] = [];

        let system = Arc::new(
            Emitters::new(
                None,
                &emitters,
                &pipework,
                10.,
                true,
                None,
                Some(3.),
                Some(18.),
                Some(0.),
                Arc::new(RwLock::new(heat_source)),
                zone,
                external_conditions.into(),
                ecodesign_controller,
                55.,
                20.,
                simulation_time_iterator.total_steps(),
                Some(Arc::new(energy_supply_conn)),
                Some(true),
                None,
            )
            .unwrap(),
        );

        assert_eq!(system.total_emitter_floor_area(), 2.5);
    }

    #[rstest]
    /// Test that UFH emitters whose areas add up to exactly the zone floor area are
    /// accepted, even where rounding error leaves their summed area marginally above it
    fn test_total_emitter_floor_area_ufh_covering_zone_floor(
        heat_source: SpaceHeatingService,
        zone: Arc<dyn SimpleZone>,
        external_conditions: ExternalConditions,
        ecodesign_controller: EcoDesignController,
        energy_supply_conn: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        // 21.6 * 3 + 15.2 = 80, the zone floor area, but summing these floats in order gives
        // 80.00000000000001
        let emitters: [WetEmitterInput; 4] =
            [21.6, 21.6, 21.6, 15.2].map(|emitter_floor_area| WetEmitterInput::Ufh {
                equivalent_specific_thermal_mass: 0.,
                system_performance_factor: 1.,
                emitter_floor_area,
                frac_convective: 0.4,
            });

        let emitter = Emitters::new(
            None,
            &emitters,
            &[],
            10.0,
            true,
            Some(3.),
            Some(3.),
            Some(6.),
            None,
            Arc::new(RwLock::new(heat_source)),
            zone,
            external_conditions.into(),
            ecodesign_controller,
            55.0,
            20.,
            simulation_time_iterator.total_steps(),
            Some(Arc::new(energy_supply_conn)),
            None,
            None,
        )
        .unwrap();

        assert_relative_eq!(
            emitter.total_emitter_floor_area(),
            80.0,
            max_relative = 1e-7
        );
    }
}
