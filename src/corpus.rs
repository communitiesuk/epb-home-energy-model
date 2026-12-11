use crate::core::common::WaterSupply;
use crate::core::controls::time_control::{
    ChargeControl, CombinationTimeControl, CompositeRangeTimeControl, Control, ControlSetPoint,
    HeatSourceControl, OnOffControl, OnOffCostMinimisingTimeControl, OnOffTimeControl,
    RangeTimeControl, ScheduleOrOnOffControl, ScheduleOrSetpointControl,
    SetpointOrCombinationControl, SetpointTimeControl, SmartApplianceControl, TimeControl,
};
use crate::core::cooling_systems::air_conditioning::AirConditioning;
use crate::core::cooling_systems::space_cool_system_base::SpaceCoolSystem;
use crate::core::energy_supply::elec_battery::ElectricBattery;
use crate::core::energy_supply::energy_supply::{
    EnergySupply, EnergySupplyBuilder, EnergySupplyConnection, EnergySupplyExportTariff,
    EnergySupplyTariffInfo, ENERGY_FROM_ENVIRONMENT_SUPPLY_NAME, UNMET_DEMAND_SUPPLY_NAME,
};
use crate::core::energy_supply::inverter::Inverter;
use crate::core::energy_supply::on_site_generation_base::OnSiteGeneration;
use crate::core::energy_supply::pv::{PhotovoltaicPanel, PhotovoltaicSystem};
use crate::core::energy_supply::tariff_data::TariffData;
use crate::core::external_conditions::ExternalConditionsDataMissingError;
use crate::core::external_conditions::{create_external_conditions, ExternalConditions};
use crate::core::heating_systems::boiler::{Boiler, BoilerServiceWaterCombi};
use crate::core::heating_systems::common::{
    HeatBatteryServiceSpace, HeatBatteryWaterService, HeatSourceWet, SpaceHeatSystem,
    SpaceHeatingService,
};
use crate::core::heating_systems::direct_electric_boiler::DirectElectricBoiler;
use crate::core::heating_systems::dry_electric_underfloor_heater::DryElectricUnderfloorHeating;
use crate::core::heating_systems::elec_storage_heater::{
    ElecStorageHeater, StorageHeaterDetailedResult,
};
use crate::core::heating_systems::emitters::Emitters;
use crate::core::heating_systems::heat_battery_drycore::{
    HeatBatteryDryCore, HeatBatteryDryCoreServiceWaterDirect,
};
use crate::core::heating_systems::heat_battery_pcm::{
    validate_no_schedule_overlap, ChargingSourceTypeSpecificData, HeatBatteryChargingSource,
    HeatBatteryPcm, HeatBatteryPcmServiceWaterDirect,
};
use crate::core::heating_systems::heat_network::{HeatNetwork, HeatNetworkServiceWaterDirect};
use crate::core::heating_systems::heat_pump::{
    HeatPump, HeatPumpEmitterType, HeatPumpHotWaterOnly,
};
use crate::core::heating_systems::instant_elec_heater::InstantElecHeater;
use crate::core::heating_systems::point_of_use::PointOfUse;
use crate::core::heating_systems::storage_tank::{
    control_max_diverter_from_control, HeatSourceWithStorageTank, HotWaterStorageTank,
    ImmersionHeater, PVDiverter, PositionedHeatSource, SmartHotWaterTank, SolarThermalSystem,
    StorageTank,
};
use crate::core::heating_systems::wwhrs::WwhrsInstantaneous;
use crate::core::material_properties::WATER;
use crate::core::pipework::{InvalidPipeworkInput, Pipework};
use crate::core::schedule::{
    expand_boolean_schedule, expand_events, expand_numeric_schedule, reject_nones, reject_nulls,
    ScheduleEvent, TypedScheduleEvent,
};
use crate::core::simulation_time::{SimulationTime, HOURS_IN_DAY};
use crate::core::simulation_time::{SimulationTimeIterator, Timestep};
use crate::core::space_heat_demand::building_element::{
    calculate_cavity_resistance, convert_uvalue_to_resistance, BuildingElement,
    BuildingElementAdjacentConditionedSpace, BuildingElementAdjacentUnconditionedSpaceSimple,
    BuildingElementGround, BuildingElementOpaque, BuildingElementPartyWall,
    BuildingElementTransparent, WindowTreatment, H_CE, H_RE, R_SI_DOWNWARDS, R_SI_HORIZONTAL,
    R_SI_UPWARDS,
};
use crate::core::space_heat_demand::internal_gains::{
    ApplianceGains, EventApplianceGains, Gains, InternalGains,
};
use crate::core::space_heat_demand::thermal_bridge::{ThermalBridge, ThermalBridging};
use crate::core::space_heat_demand::ventilation::{
    InfiltrationVentilation, MechVentType, MechanicalVentilation, VentilationDetailedResult,
};
use crate::core::space_heat_demand::zone::{
    calc_vent_heat_transfer_coeff, AirChangesPerHourArgument, HeatBalance, HeatBalanceAggregate,
    HeatBalanceNodeType, Zone, ZoneTempInternalAir,
};
use crate::core::units::{
    kelvin_to_celsius_const, Orientation360, DAYS_PER_YEAR, HOURS_PER_DAY, MILLIMETRES_IN_METRE,
    SECONDS_PER_HOUR, WATTS_PER_KILOWATT,
};
use crate::core::water_heat_demand::cold_water_source::ColdWaterSource;
#[cfg(test)]
use crate::core::water_heat_demand::dhw_demand::tests::HotWaterSourceMockKind;
use crate::core::water_heat_demand::dhw_demand::{DomesticHotWaterDemand, WaterHeatingCalculation};
use crate::core::water_heat_demand::dhw_demand::{OutletType, ELECTRIC_SHOWERS_HWS_NAME};
use crate::core::water_heat_demand::misc::WaterEventResult;
use crate::input::{
    ApplianceGains as ApplianceGainsInput, ApplianceGainsDetails,
    BuildingElement as BuildingElementInput, ChargeLevel, ChargeTargetScheduleOrControlReference,
    ColdWaterSourceDetails, ColdWaterSourceInput, Control as ControlInput, ControlCombinations,
    ControlDetails, ControlLogicType, ControlReferences, EnergyDiverter, EnergySupplyDetails,
    EnergySupplyInput, FloorData, FlowData, FuelType, HeatBattery as HeatBatteryInput,
    HeatBatteryPcmChargingSource, HeatPumpSourceType, HeatSourceControlType, HeatSourceWetDetails,
    HotWaterHeatSource as HeatSourceInput, HotWaterSourceDetails,
    InfiltrationVentilation as InfiltrationVentilationInput, Input, InputForCalcHtcHlp,
    InternalGains as InternalGainsInput, InternalGainsDetails, NumericScheduleOrControlReference,
    OnSiteGeneration as OnSiteGenerationInput, PartyWallCavityType,
    PcmBatteryChargingConfiguration, PhotovoltaicInputs,
    PhotovoltaicSystem as PhotovoltaicSystemInput,
    PhotovoltaicSystemWithPanels as PhotovoltaicSystemWithPanelsInput, PreHeatedWaterSourceDetails,
    SingleOrMap, SpaceCoolSystem as SpaceCoolSystemInput, SpaceCoolSystemDetails,
    SpaceHeatSystem as SpaceHeatSystemInput, SpaceHeatSystemDetails, SystemReference,
    TariffDataInput, ThermalBridging as ThermalBridgingInput, ThermalBridgingDetails, UValueInput,
    UnderfloorHeaterConstantFields, UnderfloorHeaterThermalMassFields, VentAdjustControlReferences,
    VentilationLeaks, VentilationShieldClass, WasteWaterHeatRecovery,
    WasteWaterHeatRecoveryDetails, WaterHeatingEvent, WaterHeatingEvents, WaterPipework,
    WetEmitter, WindShieldLocation, ZoneDictionary, ZoneInput, ZoneTemperatureControlBasis,
    MAIN_REFERENCE, PITCH_LIMIT_HORIZ_CEILING, PITCH_LIMIT_HORIZ_FLOOR,
};
use crate::input_dependency_resolvers::{
    build_heat_battery_charging_dependency_graph, build_preheated_water_source_dependency_graph,
    topological_sort_heat_battery_charging, topological_sort_preheated_water_sources,
    CircularDependencyError,
};
use crate::output::{
    Output, OutputCop, OutputCore, OutputHeatingCoolingSystem, OutputHotWaterSystems, OutputStatic,
    OutputSummary, OutputSummaryEnergySupply, OutputSummaryPeakElectricityConsumption,
    OutputZoneData,
};
use crate::output::{OutputEmitters, OutputMetadata};
use crate::statistics::percentile;
use crate::summing::precise_sum;
use crate::StringOrNumber;
use crate::{convert_profile_to_daily, HEM_VERSION};
use accurate::{sum::Sum2, traits::*};
use anyhow::{anyhow, bail};
use approx::relative_eq;
use arcstr::ArcStr;
use atomic_float::AtomicF64;
use chrono::{prelude::*, TimeDelta};
use erased_serde::__private::serde::Serializer;
use indexmap::{indexmap, IndexMap, IndexSet};
#[cfg(feature = "indicatif")]
use indicatif::{ProgressBar, ProgressIterator, ProgressStyle};
use itertools::Itertools;
use ordered_float::OrderedFloat;
use parking_lot::{Mutex, RwLock};
use serde::{Deserialize, Serialize};
use serde_enum_str::{Deserialize_enum_str, Serialize_enum_str};
use std::borrow::Cow;
use std::default::Default;
use std::fmt::{Display, Formatter};
use std::fs::File;
use std::hash::Hash;
use std::io::BufReader;
use std::iter::Sum;
use std::ops::{Add, AddAssign, Deref, Div};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use thiserror::Error;

const TEMP_SETPNT_HEAT_NONE: f64 = kelvin_to_celsius_const(0.0);
const TEMP_SETPNT_COOL_NONE: f64 = kelvin_to_celsius_const(1.4e32);

/// Count unmet demand only where it rises from one timestep to the next.
///
/// While a shortfall persists, the demand still needed to reach setpoint is recorded again
/// in every timestep it lasts, so summing the series counts the same deficit repeatedly and
/// the total grows as the timestep shortens. Counting only the rises removes that
/// repetition: a fall means the zone has moved back toward setpoint, so the deficit already
/// counted covers it and nothing further is attributable to that timestep.
///
/// The result is a lower bound on the energy needed to hold the setpoint rather than a
/// measure of it. A shortfall that persists without deepening contributes nothing to the
/// incremental unmet demand after the timestep it began in, while holding the setpoint would
/// call for energy in each of those timesteps. How far the result falls below the energy
/// needed to hold the setpoint depends on how long shortfalls last, so the two are not
/// related by a fixed factor.
///
/// The value before the first timestep is taken as zero, so a shortfall in the first
/// timestep is counted in full. Zone node temperatures are converged at the setpoint before
/// the run begins, so no earlier deficit exists for it to be measured against.
fn demand_unmet_incremental(demand_unmet: &[f64]) -> Vec<f64> {
    let mut demand_unmet_prev = 0.0;
    let mut demand_unmet_incremental = Vec::with_capacity(demand_unmet.len());
    for demand in demand_unmet {
        demand_unmet_incremental.push(0.0f64.max(*demand - demand_unmet_prev));
        demand_unmet_prev = *demand;
    }

    demand_unmet_incremental
}

// used for calculations re internal gains from pipework
const FRAC_DHW_ENERGY_INTERNAL_GAINS: f64 = 0.25;

fn control_from_input(
    control_input: &ControlInput,
    external_conditions: Arc<ExternalConditions>,
    simulation_time_iterator: &SimulationTimeIterator,
    obscure_error_reporter: &ObscureErrorReporter,
) -> Result<Controls, BuildError> {
    let mut core: Vec<HeatSourceControl> = Default::default();
    let mut extra: IndexMap<ArcStr, Control> = Default::default();

    // this is very ugly(!) but is just a reflection of the lack of clarity in the schema
    // and the way the variants-struct crate works;
    // we should be able to improve it in time
    if let Some(control) = &control_input.hot_water_timer.as_ref() {
        let ctrl = single_control_from_details(
            "hw timer",
            control,
            external_conditions.clone(),
            simulation_time_iterator,
            control_input,
            obscure_error_reporter,
        )?;

        core.push(HeatSourceControl::HotWaterTimer(ctrl));
    }
    if let Some(control) = &control_input.window_opening.as_ref() {
        let ctrl = single_control_from_details(
            "window opening",
            control,
            external_conditions.clone(),
            simulation_time_iterator,
            control_input,
            obscure_error_reporter,
        )?;

        core.push(HeatSourceControl::WindowOpening(ctrl));
    }
    for (name, control) in &control_input.extra {
        let ctrl = single_control_from_details(
            name,
            control,
            external_conditions.clone(),
            simulation_time_iterator,
            control_input,
            obscure_error_reporter,
        )?;

        extra.insert(name.to_string().into(), ctrl);
    }

    Ok(Controls::new(core, extra))
}

fn single_control_from_details(
    name: &str,
    details: &ControlDetails,
    external_conditions: Arc<ExternalConditions>,
    simulation_time_iterator: &SimulationTimeIterator,
    control_input: &ControlInput,
    obscure_error_reporter: &ObscureErrorReporter,
) -> Result<Control, BuildError> {
    Ok(match details {
        ControlDetails::OnOffTimer {
            start_day,
            time_series_step,
            schedule,
            allow_null,
            ..
        } => {
            let nullable = allow_null.unwrap_or(false);
            let schedule = if nullable {
                expand_boolean_schedule(schedule)
            } else {
                reject_nones(expand_boolean_schedule(schedule))?
            };
            Control::OnOffTime(
                OnOffTimeControl::new(schedule, *start_day, *time_series_step).into(),
            )
        }
        ControlDetails::SetpointTimer {
            start_day,
            time_series_step,
            advanced_start,
            setpoint_bounds,
            schedule,
            anticipate_setpoint_change,
            ..
        } => Control::SetpointTime(
            SetpointTimeControl::new(
                expand_numeric_schedule(schedule),
                *start_day,
                *time_series_step,
                *setpoint_bounds,
                advanced_start.unwrap_or(0.).into(),
                simulation_time_iterator.step_in_hours(),
                *anticipate_setpoint_change,
            )
            .into(),
        ),
        ControlDetails::ChargeTarget {
            charge_level,
            external_sensor,
            charge_target_schedule_or_control:
                ChargeTargetScheduleOrControlReference::Schedule(schedule),
            start_day,
            time_series_step,
            temp_charge_cut,
            temp_charge_cut_delta,
            logic_type,
            charge_calc_time,
            ..
        } => {
            let schedule = reject_nulls(expand_boolean_schedule(schedule))?;
            let temp_charge_cut_delta = temp_charge_cut_delta
                .as_ref()
                .map(|schedule| anyhow::Ok(reject_nulls(expand_numeric_schedule(schedule))?))
                .transpose()?;
            let logic_type = logic_type.unwrap_or_default();

            // Simulation manual charge control
            // Set charge level to 1.0 (max) for each day of simulation (plus 1)
            let vec_size = ((simulation_time_iterator.total_steps() as f64
                * simulation_time_iterator.step_in_hours()
                / 24.0)
                + 1.0)
                .ceil() as usize;
            // if charge_level is present in input, overwrite initial vector
            // user can specify a vector with all days (plus 1), or as a single float value to be used for each day
            let charge_level_vec = if let Some(charge) = charge_level {
                let required_length = vec_size;
                let charge_level_vec = match charge {
                    ChargeLevel::List(charge_vec) => charge_vec.iter().map(|x| Some(*x)).collect(),
                    ChargeLevel::Single(charge) => {
                        vec![Some(*charge); vec_size]
                    }
                    ChargeLevel::Schedule(schedule) => expand_numeric_schedule(schedule),
                };
                // Ensure charge_level has the required length by appending the last value as many times as necessary
                if charge_level_vec.len() < required_length {
                    return Err(
                        BuildError::InsufficientControlChargeLevelValuesForSimulation {
                            name: name.into(),
                            values_count: charge_level_vec.len(),
                            required_length,
                        },
                    );
                }

                charge_level_vec
            } else {
                vec![Some(1.0); vec_size]
            };

            Control::Charge(
                ChargeControl::new(
                    logic_type,
                    schedule,
                    simulation_time_iterator,
                    *start_day,
                    *time_series_step,
                    charge_level_vec,
                    *temp_charge_cut,
                    temp_charge_cut_delta,
                    Some(external_air_temp_with_offset_fn(
                        external_conditions.clone(),
                    )),
                    external_sensor.clone(),
                    Some(*charge_calc_time),
                    obscure_error_reporter.clone(),
                )?
                .into(),
            )
        }
        ControlDetails::OnOffCostMinimising {
            start_day,
            time_series_step,
            time_on_daily,
            schedule,
            ..
        } => Control::OnOffMinimisingTime(
            OnOffCostMinimisingTimeControl::new(
                reject_nulls(expand_numeric_schedule(schedule))?,
                simulation_time_iterator,
                *start_day,
                *time_series_step,
                *time_on_daily,
            )?
            .into(),
        ),
        ControlDetails::CombinationTime { combination } => {
            // resolved controls needs to be: IndexMap<ArcStr, Control>

            /// Recursively collects all unique controls from the combination control dictionary.
            ///
            /// Args:
            ///    * `control_combination` : The combination control dictionary.
            ///    * `current_key` (str): The current key to process in the dictionary.
            ///    * `visited` (set): A set to track visited keys to detect circular references.
            fn collect_controls(
                control_combinations: &ControlCombinations,
                current_key: &str,
                visited: Option<&mut IndexSet<ArcStr>>,
                control_input: &ControlInput,
                external_conditions: Arc<ExternalConditions>,
                simulation_time_iterator: &SimulationTimeIterator,
                obscure_error_reporter: &ObscureErrorReporter,
            ) -> Result<IndexMap<ArcStr, Control>, BuildError> {
                let mut empty_set: IndexSet<ArcStr> = Default::default();
                let visited = visited.unwrap_or(&mut empty_set);
                let mut controls: IndexSet<ArcStr> = Default::default();

                if visited.contains(current_key) {
                    return Err(BuildError::CircularReferenceDetectedInCombinationControl(
                        current_key.into(),
                    ));
                }
                visited.insert(current_key.into());

                if control_combinations.contains_key(current_key) {
                    let control = &control_combinations[current_key];
                    for ctrl in control.controls.iter() {
                        if control_combinations.contains_key(ctrl) {
                            // If the control is another combination
                            controls.extend(
                                collect_controls(
                                    control_combinations,
                                    ctrl,
                                    Some(visited),
                                    control_input,
                                    external_conditions.clone(),
                                    simulation_time_iterator,
                                    obscure_error_reporter,
                                )?
                                .keys()
                                .cloned(),
                            );
                        } else {
                            controls.insert(ctrl.clone());
                        }
                    }
                }

                let control_instances = controls
                    .iter()
                    .map(|control_name| {
                        let control_details = match control_input.get(control_name) {
                            Some(control_details) => control_details,
                            None => {
                                return Err(BuildError::BadControlReference(
                                    control_name.to_string(),
                                ))
                            }
                        };
                        let control = match single_control_from_details(
                            control_name,
                            control_details,
                            external_conditions.clone(),
                            simulation_time_iterator,
                            control_input,
                            obscure_error_reporter,
                        ) {
                            Ok(c) => c,
                            Err(_) => {
                                return Err(BuildError::BadControlReferenceForCombinationControl(
                                    control_name.to_string(),
                                ));
                            }
                        };

                        Ok((control_name.clone(), control))
                    })
                    .collect::<Result<_, _>>()?;

                Ok(control_instances)
            }

            let resolved_controls = collect_controls(
                combination,
                MAIN_REFERENCE,
                None,
                control_input,
                external_conditions,
                simulation_time_iterator,
                obscure_error_reporter,
            )?;

            // a CombinationTimeControl takes control types that can be expressed as a TimeControl
            // not all controls can, and if any here do not then this is an invalid input
            let resolved_controls = resolved_controls
                .into_iter()
                .map(|(name, control)| {
                    anyhow::Ok((
                        name.clone(),
                        Option::<TimeControl>::from(control).ok_or_else(|| {
                            BuildError::IncompatibleControl(format!(
                                "Provided control type '{name}' not expressible as TimeControl"
                            ))
                        })?,
                    ))
                })
                .try_collect()?;

            Control::CombinationTime(
                CombinationTimeControl::new(combination.clone(), resolved_controls)?.into(),
            )
        }
        ControlDetails::RangeTimer {
            start_day,
            time_series_step,
            advanced_start,
            schedule_lower,
            schedule_upper,
        } => {
            let schedule_or_control_lower: ScheduleOrSetpointControl = match schedule_lower {
                NumericScheduleOrControlReference::Schedule(schedule) => {
                    expand_numeric_schedule(schedule).into()
                }
                NumericScheduleOrControlReference::ControlReference(control_name) => {
                    let control = get_referenced_control(
                        external_conditions.clone(),
                        simulation_time_iterator,
                        control_input,
                        control_name,
                        obscure_error_reporter,
                    )?;
                    ScheduleOrSetpointControl::Control(
                        Option::<ControlSetPoint>::from(control).ok_or_else(|| {
                            BuildError::IncompatibleControl(format!("Control '{control_name}' for a range timer needs to be a setpoint control."))
                        })?,
                    )
                }
            };

            let schedule_or_control_upper: ScheduleOrSetpointControl = match schedule_upper {
                NumericScheduleOrControlReference::Schedule(schedule) => {
                    ScheduleOrSetpointControl::Schedule(expand_numeric_schedule(schedule))
                }
                NumericScheduleOrControlReference::ControlReference(control_name) => {
                    let control = get_referenced_control(
                        external_conditions.clone(),
                        simulation_time_iterator,
                        control_input,
                        control_name,
                        obscure_error_reporter,
                    )?;
                    ScheduleOrSetpointControl::Control(
                        Option::<ControlSetPoint>::from(control).ok_or_else(|| {
                            BuildError::IncompatibleControl(format!("Control '{control_name}' for a range timer needs to be a setpoint control."))
                        })?,
                    )
                }
            };

            let range_time_control = RangeTimeControl::new(
                schedule_or_control_lower,
                schedule_or_control_upper,
                simulation_time_iterator.step_in_hours(),
                *start_day,
                *time_series_step,
                advanced_start.unwrap_or(0.0f64).into(),
            )?;
            Control::RangeTime(range_time_control.into())
        }
        ControlDetails::ChargeTarget {
            charge_level: charge_level_input,
            external_sensor,
            logic_type,
            temp_charge_cut,
            temp_charge_cut_delta,
            charge_calc_time,
            start_day,
            time_series_step,
            charge_target_schedule_or_control: schedule_or_control,
        } => {
            let temp_charge_cut_delta = if let Some(temp_charge_cut_delta) = temp_charge_cut_delta {
                Some(reject_nulls(expand_numeric_schedule(
                    temp_charge_cut_delta,
                ))?)
            } else {
                None
            };

            let logic_type = logic_type.unwrap_or(ControlLogicType::Manual);

            // Determine the required length for charge_level
            let required_length = ((simulation_time_iterator.total_steps() as f64
                * simulation_time_iterator.step_in_hours())
            .ceil()
                / HOURS_IN_DAY as f64
                + 1.) as usize;

            // Simulating manual charge control
            // Set charge_level to 1.0 (max) for each day of simulation (plus 1)
            let mut charge_level = vec![1.0; required_length].into_iter().map(Some).collect();

            // If charge_level is present in the input file overwrite initial vector
            // User can specify a vector with all days (plus 1), or as a single float value to be used for each day
            if let Some(charge_level_input) = charge_level_input {
                charge_level = match charge_level_input {
                    ChargeLevel::Schedule(schedule) => expand_numeric_schedule(schedule),
                    ChargeLevel::List(schedule_list) => {
                        schedule_list.iter().cloned().map(Some).collect()
                    }
                    ChargeLevel::Single(single_value) => vec![Some(*single_value); required_length],
                };

                // A list or schedule must supply one value per day of the simulation period.
                // A shorter sequence is most likely an input error, so reject it. A single
                // value (handled above) is broadcast to every day.
                if charge_level.len() < required_length {
                    return Err(
                        BuildError::InsufficientControlChargeLevelValuesForSimulation {
                            name: name.into(),
                            required_length,
                            values_count: charge_level.len(),
                        },
                    );
                }
            }

            let charge_time_control: ScheduleOrOnOffControl = match schedule_or_control {
                ChargeTargetScheduleOrControlReference::ChargeTimeControl(control_reference) => {
                    OnOffControl::from(single_control_from_details(
                        name,
                        control_input
                            .get(control_reference.as_str())
                            .ok_or_else(|| {
                                BuildError::BadControlReference(control_reference.to_string())
                            })?,
                        external_conditions.clone(),
                        simulation_time_iterator,
                        control_input,
                        obscure_error_reporter,
                    )?)
                    .into()
                }
                ChargeTargetScheduleOrControlReference::Schedule(schedule) => {
                    reject_nulls(expand_boolean_schedule(schedule))?.into()
                }
            };

            Control::Charge(Arc::new(ChargeControl::new(
                logic_type,
                charge_time_control,
                simulation_time_iterator,
                *start_day,
                *time_series_step,
                charge_level,
                *temp_charge_cut,
                temp_charge_cut_delta,
                external_air_temp_with_offset_fn(external_conditions.clone()).into(),
                external_sensor.clone(),
                Some(*charge_calc_time),
                obscure_error_reporter.clone(),
            )?))
        }
    })
}

fn get_referenced_control(
    external_conditions: Arc<ExternalConditions>,
    simulation_time_iterator: &SimulationTimeIterator,
    control_input: &ControlInput,
    control_name: &ArcStr,
    obscure_error_reporter: &ObscureErrorReporter,
) -> Result<Control, BuildError> {
    let control_details = match control_input.get(control_name) {
        Some(control_details) => control_details,
        None => {
            return Err(BuildError::BadControlReference(control_name.to_string()));
        }
    };

    single_control_from_details(
        control_name,
        control_details,
        external_conditions.clone(),
        simulation_time_iterator,
        control_input,
        obscure_error_reporter,
    )
}

fn init_resistance_or_uvalue_from_data(
    thermal_resistance_construction: Option<f64>,
    u_value: Option<f64>,
    pitch: f64,
    building_element_name: &ArcStr,
) -> Result<f64, BuildError> {
    Ok(
        if let Some(thermal_resistance_construction) = thermal_resistance_construction {
            thermal_resistance_construction
        } else {
            convert_uvalue_to_resistance(
                u_value.ok_or_else(|| {
                    BuildError::UValueOrThermalResistanceConstructionNotProvided {
                        building_element: building_element_name.to_string(),
                    }
                })?,
                pitch,
            )
        },
    )
}

fn init_resistance_or_uvalue_from_input_struct(
    data: &UValueInput,
    pitch: f64,
    building_element_name: &ArcStr,
) -> Result<f64, BuildError> {
    let (thermal_resistance_construction, u_value) = match data {
        UValueInput::UValue { u_value, .. } => (None, Some(*u_value)),
        UValueInput::ThermalResistanceConstruction {
            thermal_resistance_construction,
        } => (Some(*thermal_resistance_construction), None),
    };
    init_resistance_or_uvalue_from_data(
        thermal_resistance_construction,
        u_value,
        pitch,
        building_element_name,
    )
}

/// Return thermal resistance of construction (thermal_resistance_construction) based on alternative inputs
///
/// User will either provide thermal_resistance_construction directly or provide u_value which needs to be converted
fn init_resistance_or_uvalue(
    element: &BuildingElementInput,
    element_name: &ArcStr,
) -> Result<f64, BuildError> {
    fn params_from_u_value_input_and_pitch(
        u_value_input: &UValueInput,
        pitch: f64,
    ) -> (Option<f64>, Option<f64>, f64) {
        let (thermal_resistance_construction, u_value) = match u_value_input {
            UValueInput::UValue { u_value, .. } => (None, Some(*u_value)),
            UValueInput::ThermalResistanceConstruction {
                thermal_resistance_construction,
            } => (Some(*thermal_resistance_construction), None),
        };
        (thermal_resistance_construction, u_value, pitch)
    }

    let (thermal_resistance_construction, u_value, pitch) = match element {
        BuildingElementInput::Opaque {
            u_value_input,
            pitch,
            ..
        } => params_from_u_value_input_and_pitch(u_value_input, *pitch),
        BuildingElementInput::Transparent {
            u_value_input,
            pitch,
            ..
        } => params_from_u_value_input_and_pitch(u_value_input, *pitch),
        BuildingElementInput::Ground { pitch, u_value, .. } => (None, Some(*u_value), *pitch),
        BuildingElementInput::AdjacentConditionedSpace {
            pitch,
            u_value_input,
            ..
        } => params_from_u_value_input_and_pitch(u_value_input, *pitch),
        BuildingElementInput::AdjacentUnconditionedSpace {
            pitch,
            u_value_input,
            ..
        } => params_from_u_value_input_and_pitch(u_value_input, *pitch),
        BuildingElementInput::PartyWall {
            pitch,
            u_value_input,
            ..
        } => params_from_u_value_input_and_pitch(u_value_input, *pitch),
    };
    init_resistance_or_uvalue_from_data(
        thermal_resistance_construction,
        u_value,
        pitch,
        element_name,
    )
}

/// Calculate heat transfer coefficient (HTC) and heat loss parameter (HLP)
/// according to the SAP10.2 specification
pub fn calc_htc_hlp<T: InputForCalcHtcHlp>(
    input: &T,
    obscure_error_reporter: Option<&ObscureErrorReporter>,
) -> anyhow::Result<HtcHlpCalculation> {
    let simtime = input.simulation_time();
    let external_conditions = Arc::from(create_external_conditions(
        (*input.external_conditions()).clone(),
        &simtime.iter(),
    )?);
    let energy_supply_unmet_demand =
        EnergySupplyBuilder::new(FuelType::UnmetDemand, simtime.iter().total_steps()).build()?;
    let mut energy_supplies: IndexMap<ArcStr, Arc<RwLock<EnergySupply>>> = [(
        arcstr::literal!("_unmet_demand"),
        Arc::new(RwLock::new(energy_supply_unmet_demand)),
    )]
    .into();
    for (name, data) in input.energy_supply().iter() {
        energy_supplies.insert(
            name.into(),
            Arc::new(RwLock::new(
                EnergySupplyBuilder::new(data.fuel, simtime.iter().total_steps()).build()?,
            )),
        );
    }

    let obscure_error_reporter = obscure_error_reporter.cloned().unwrap_or_default();

    let controls = control_from_input(
        input.control(),
        external_conditions.clone(),
        &simtime.iter(),
        &obscure_error_reporter,
    )?;
    let ventilation = InfiltrationVentilation::create(
        input.infiltration_ventilation(),
        input.zone(),
        false,
        &energy_supplies,
        &controls,
        None,
        None,
        None,
    )?;

    fn calc_heat_loss(data: &BuildingElementInput, element_name: &ArcStr) -> anyhow::Result<f64> {
        // Calculate thermal_resistance_construction from u_value if only the latter has been provided
        let thermal_resistance_construction = init_resistance_or_uvalue(data, element_name)?;
        let r_si = match data.pitch() {
            PITCH_LIMIT_HORIZ_CEILING..=PITCH_LIMIT_HORIZ_FLOOR => R_SI_HORIZONTAL,
            ..PITCH_LIMIT_HORIZ_CEILING => R_SI_UPWARDS,
            PITCH_LIMIT_HORIZ_FLOOR.. => R_SI_DOWNWARDS,
            _ => unreachable!("Rust cannot tell that above is exhaustive"),
        };
        let r_se = 1. / (H_CE + H_RE);

        Ok(match data {
            BuildingElementInput::Opaque { area, .. } => {
                let u_value = 1.0 / (thermal_resistance_construction + r_se + r_si);
                *area * u_value
            }
            BuildingElementInput::Transparent { height, width, .. } => {
                let r_curtains_blinds = 0.04;
                let u_value =
                    1.0 / (thermal_resistance_construction + r_se + r_si + r_curtains_blinds);
                let area = height * width;
                area * u_value
            }
            BuildingElementInput::Ground { area, u_value, .. } => *area * *u_value,
            BuildingElementInput::AdjacentConditionedSpace { .. } => 0.,
            BuildingElementInput::AdjacentUnconditionedSpace { area, .. } => {
                let u_value = 1.0 / (thermal_resistance_construction + r_se + r_si);
                area * u_value
            }
            BuildingElementInput::PartyWall {
                area,
                party_wall_cavity_data,
                ..
            } => {
                //Party wall calculations follow same approach as adjacent unconditioned space
                let r_se = calculate_cavity_resistance(
                    &PartyWallCavityType::from(*party_wall_cavity_data),
                    party_wall_cavity_data.party_wall_lining_type().as_ref(),
                    party_wall_cavity_data.thermal_resistance_cavity(),
                )?;
                let u_value = 1.0 / (thermal_resistance_construction + r_se + r_si);
                area * u_value
            }
        })
    }

    fn calc_heat_transfer_coeff(data: &ThermalBridgingInput) -> f64 {
        // If data is for individual thermal bridges, initialise the relevant
        // objects and return a list of them. Otherwise, just use the overall
        // figure given.
        match data {
            ThermalBridgingInput::Elements(bridges) => bridges
                .values()
                .map(|bridge| match bridge {
                    ThermalBridgingDetails::Linear {
                        linear_thermal_transmittance,
                        length,
                        ..
                    } => *linear_thermal_transmittance * *length,
                    ThermalBridgingDetails::Point {
                        heat_transfer_coefficient,
                    } => *heat_transfer_coefficient,
                })
                .sum::<f64>(),
            ThermalBridgingInput::Number(num) => *num,
        }
    }

    let calc_htc = |zone: &ZoneInput| -> anyhow::Result<(f64, f64, f64)> {
        let wind_speed = external_conditions.wind_speed_annual()?;
        let wind_direction = external_conditions.wind_direction_annual()?;
        let temp_int_air = input.temp_internal_air_static_calcs();
        let temp_ext_air = external_conditions.air_temp_annual_daily_average_min();
        let ach_min = input.infiltration_ventilation().ach_min_static_calcs;
        let ach_max = input.infiltration_ventilation().ach_max_static_calcs;
        let initial_r_v_arg = input
            .infiltration_ventilation()
            .vent_opening_ratio_init
            .unwrap_or(1.);

        // Adjust vent position if required to attempt to meet min or max ach
        let r_v_arg = ventilation.find_r_v_arg_within_bounds(
            ach_min,
            ach_max,
            initial_r_v_arg,
            wind_speed,
            wind_direction,
            temp_int_air,
            temp_ext_air,
            Some(0.),
            0.,
            None,
            simtime.iter().current_iteration(),
        )?;
        let air_changes_per_hour = ventilation.calc_air_changes_per_hour(
            wind_speed,
            wind_direction,
            temp_int_air,
            temp_ext_air,
            r_v_arg,
            Some(0.),
            0.,
            Some(ReportingFlag::Min),
            true.into(),
            simtime.iter().current_iteration(),
        )?;
        let total_vent_heat_loss = calc_vent_heat_transfer_coeff(zone.volume, air_changes_per_hour);

        // Calculate fabric heat loss and total floor area
        let total_fabric_heat_loss = zone
            .building_elements
            .iter()
            .map(|(element_name, element)| calc_heat_loss(element, element_name))
            .try_collect::<f64, Vec<f64>, anyhow::Error>()?
            .sum_with_accumulator::<Sum2<_>>();

        // Read in thermal bridging data
        let tb_heat_trans_coeff = calc_heat_transfer_coeff(&zone.thermal_bridging);

        Ok((
            total_fabric_heat_loss,
            tb_heat_trans_coeff,
            total_vent_heat_loss,
        ))
    };

    // Calculate the total fabric heat loss, total heat capacity, total ventilation heat
    // loss and total heat transfer coeffient for thermal bridges across all zones

    let mut htc_map: IndexMap<ArcStr, f64> = Default::default();
    let mut hlp_map: IndexMap<ArcStr, f64> = Default::default();
    let mut zone_area: IndexMap<ArcStr, f64> = Default::default();

    for (z_name, zone) in input.zone().iter() {
        let (fabric_heat_loss, thermal_bridges, vent_heat_loss) = calc_htc(zone)?;
        // Calculate the heat transfer coefficent (HTC), in W / K
        // TODO (from Python) check ventilation losses are correct
        let htc = fabric_heat_loss + thermal_bridges + vent_heat_loss;
        let hlp = htc / zone.area;
        htc_map.insert(z_name.into(), htc);
        hlp_map.insert(z_name.into(), hlp);
        zone_area.insert(z_name.into(), zone.area);
    }

    let total_htc = htc_map.values().copied().sum_with_accumulator::<Sum2<_>>();
    let total_floor_area = zone_area
        .values()
        .copied()
        .sum_with_accumulator::<Sum2<_>>();
    let total_hlp = total_htc / total_floor_area;

    Ok(HtcHlpCalculation {
        total_htc,
        total_hlp,
        htc_map,
        _hlp_map: hlp_map,
    })
}

#[derive(Debug, Error)]
pub enum CalcHtcHlpError {
    #[error("Control not found in provided controls: {0}")]
    ControlNotFound(ArcStr),
}

pub struct HtcHlpCalculation {
    pub(crate) total_htc: f64,
    pub(crate) total_hlp: f64,
    pub htc_map: IndexMap<ArcStr, f64>,
    pub(crate) _hlp_map: IndexMap<ArcStr, f64>,
}

#[derive(Debug)]
pub struct Corpus {
    pub(crate) simulation_time: Arc<SimulationTimeIterator>,
    pub(crate) external_conditions: Arc<ExternalConditions>,
    pre_heated_water_sources: IndexMap<ArcStr, HotWaterStorageTank>,
    pub(crate) energy_supplies: IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    pub(crate) internal_gains: InternalGainsCollection,
    pub(crate) domestic_hot_water_demand: DomesticHotWaterDemand,
    r_v_arg: AtomicF64,
    #[cfg(test)]
    wwhrs: IndexMap<ArcStr, Arc<Mutex<WwhrsInstantaneous>>>,
    pub(crate) ventilation: Arc<InfiltrationVentilation>,
    pub(crate) zones: IndexMap<ArcStr, Arc<Zone>>,
    pub(crate) energy_supply_conn_unmet_demand_zone: IndexMap<ArcStr, Arc<EnergySupplyConnection>>,
    pub(crate) heat_system_name_for_zone: IndexMap<ArcStr, Vec<ArcStr>>,
    pub(crate) cool_system_name_for_zone: IndexMap<ArcStr, Vec<ArcStr>>,
    pub total_floor_area: f64,
    pub(crate) total_volume: f64,
    pub(crate) heat_sources_wet: IndexMap<ArcStr, WetHeatSource>,
    pub(crate) hot_water_sources: IndexMap<ArcStr, HotWaterSource>,
    pub(crate) heat_sources_wet_with_buffer_tank: Vec<ArcStr>,
    heat_source_wet_boilers: Vec<Arc<RwLock<Boiler>>>,
    charging_connection_names_for_heat_battery: IndexMap<ArcStr, Vec<ArcStr>>,
    heat_battery_names_for_hot_water_source: IndexMap<ArcStr, Vec<ArcStr>>,
    heat_battery_names_for_space_heat_systems: IndexMap<ArcStr, Vec<ArcStr>>,
    pub(crate) space_heat_systems: IndexMap<ArcStr, Arc<Mutex<SpaceHeatSystem>>>,
    pub(crate) space_cool_systems: IndexMap<ArcStr, AirConditioning>,
    pub(crate) on_site_generation: IndexMap<ArcStr, PhotovoltaicSystem>,
    pub(crate) diverters: Vec<Arc<RwLock<PVDiverter>>>,
    control_setpoint_system: IndexMap<ArcStr, ControlSetPoint>,
    required_vent_data: Option<RequiredVentData>,
    energy_supply_conn_names_for_hot_water_source: IndexMap<ArcStr, Vec<ArcStr>>,
    energy_supply_conn_names_for_space_heat_systems: IndexMap<ArcStr, ArcStr>,
    hotwatersource_name_for_heatsourcewet_service: IndexMap<ArcStr, ArcStr>,
    timestep_end_calcs: Arc<RwLock<Vec<HeatSystem>>>,
    initial_loop: AtomicBool,
    detailed_output_heating_cooling: bool,
    vent_adjust_control: VentAdjustControl,
    temp_internal_air_prev: Arc<AtomicF64>,
    smart_appliance_controls: IndexMap<ArcStr, Arc<SmartApplianceControl>>,
    input: Arc<Input>,
    obscure_error_reporter: ObscureErrorReporter,
}

impl Corpus {
    pub(crate) fn from_inputs(
        input: Arc<Input>,
        external_conditions: Option<&ExternalConditions>,
        tariff_file_path: Option<&str>,
        output_options: &OutputOptions,
    ) -> Result<Self, BuildError> {
        let simulation_time_iterator = Arc::new(input.simulation_time.iter());

        let external_conditions = Arc::new(match external_conditions {
            Some(external_conditions) => external_conditions.clone(),
            None => create_external_conditions(
                input.external_conditions.as_ref().to_owned(),
                &simulation_time_iterator,
            )?,
        });

        let tariff_data: Option<TariffData> = input
            .tariff_data
            .as_ref()
            .map(|tariff_data_input| {
                let TariffDataInput {
                    start_day,
                    time_series_step,
                    prices,
                } = tariff_data_input;
                anyhow::Ok(TariffData::new(
                    &simulation_time_iterator,
                    start_day.map(|s| s as u32),
                    *time_series_step,
                    TariffData::expand_prices_schedule(prices)?,
                )?)
            })
            .transpose()?;

        let obscure_error_reporter = ObscureErrorReporter::default();

        let diverter_types: DiverterTypes = input
            .energy_supply
            .iter()
            .flat_map(|(name, supply)| {
                diverter_from_energy_supply(supply).map(|diverter| {
                    (
                        name.into(),
                        match diverter {
                            SingleOrMap::Single(diverter) => {
                                indexmap! { arcstr::literal!("diverter") => diverter }
                            }
                            SingleOrMap::Map(diverters) => diverters,
                        },
                    )
                })
            })
            .collect();
        let mut diverters: Vec<Arc<RwLock<PVDiverter>>> = Default::default();

        let cold_water_sources = cold_water_sources_from_input(&input.cold_water_source);
        let wwhrs = wwhrs_from_input(
            input.waste_water_heat_recovery.as_ref(),
            &cold_water_sources,
        )?;

        let mut energy_supplies = energy_supplies_from_input(
            &input.energy_supply,
            simulation_time_iterator.clone().as_ref(),
            tariff_file_path,
            tariff_data.map(Into::into),
            external_conditions.clone(),
        )?;

        let controls = control_from_input(
            &input.control,
            external_conditions.clone(),
            simulation_time_iterator.clone().as_ref(),
            &obscure_error_reporter,
        )?;

        let event_schedules_start_day = input.water_heating_events.start_day;

        let event_schedules = event_schedules_from_input(
            &input.water_heating_events,
            simulation_time_iterator.as_ref(),
            event_schedules_start_day,
        )?;

        let total_volume = input
            .zone
            .values()
            .map(|zone| zone.volume)
            .sum_with_accumulator::<Sum2<_>>();

        let mut heat_system_name_for_zone: IndexMap<ArcStr, Vec<ArcStr>> = Default::default();
        let mut cool_system_name_for_zone: IndexMap<ArcStr, Vec<ArcStr>> = Default::default();

        let SmartAirBrickData {
            control_name: smart_air_brick_control_name,
            vents_open_during_airtightness_test,
            total_smart_air_brick_floor_area,
            total_external_floor_area,
        } = extract_smart_air_brick_data(&input.zone)?;

        // Resolve control object for smart air brick and calculate floor area function
        let smart_air_brick_control = smart_air_brick_control_name
            .map(|name| {
                let control = controls
                    .get_with_string(name.as_str())
                    .ok_or_else(|| BuildError::BadControlReference(name.to_string()));

                if let Ok(Control::SetpointTime(control)) = control {
                    Ok(control)
                } else {
                    Err(BuildError::IncompatibleControl(
                        "Smart air brick control must be a setpoint time control.".into(),
                    ))
                }
            })
            .transpose()?;
        let smart_air_brick_floor_area_fraction =
            if smart_air_brick_control.is_some() && total_external_floor_area > 0. {
                total_smart_air_brick_floor_area / total_external_floor_area
            } else {
                1.0
            };

        // infiltration ventilation
        let (infiltration_ventilation, window_adjust_control, vent_adjust_control) =
            infiltration_ventilation_from_input(
                &input.zone,
                &input.infiltration_ventilation,
                &controls,
                &mut energy_supplies,
                output_options.detailed_output_heating_cooling,
                smart_air_brick_control,
                vents_open_during_airtightness_test,
                smart_air_brick_floor_area_fraction,
            )?;

        let infiltration_ventilation = Arc::from(infiltration_ventilation);

        let required_vent_data = required_vent_data_from_input(&input.control)?;

        // Build the zones in their declared processing order, so that order is applied
        // consistently everywhere they are iterated. When a source is shared between zones and
        // cannot meet their combined demand, the zone stored first is served first and takes
        // priority on the limited output, so the order is an explicit declared input. Where it
        // is omitted at most one zone is heated and at most one cooled (enforced on input), so
        // input order is used and cannot affect results.
        let zone_processing_order: Vec<ArcStr> = input
            .zone_processing_order
            .as_ref()
            .map(|zones| zones.iter().cloned().collect_vec())
            .unwrap_or_else(|| input.zone.keys().cloned().collect_vec());

        let zones: IndexMap<ArcStr, Arc<Zone>> = zone_processing_order
            .iter()
            .map(|zone_name| -> Result<(ArcStr, Arc<Zone>), BuildError> {
                let zone = &input.zone[zone_name];
                Ok((zone_name.clone(), {
                    let zone_for_corpus = zone_from_input(
                        zone,
                        zone_name.as_str(),
                        &mut heat_system_name_for_zone,
                        &mut cool_system_name_for_zone,
                        external_conditions.clone(),
                        infiltration_ventilation.clone(),
                        window_adjust_control.clone(),
                        &controls,
                        &input.infiltration_ventilation.shield_class,
                        output_options.print_heat_balance,
                        simulation_time_iterator.clone().as_ref(),
                    )?;

                    Arc::new(zone_for_corpus)
                }))
            })
            .collect::<Result<_, _>>()?;

        let energy_supply_conn_unmet_demand_zone = set_up_energy_supply_unmet_demand_zones(
            energy_supplies[UNMET_DEMAND_SUPPLY_NAME].clone(),
            &zone_processing_order,
        );

        // The setpoint control each space heating and cooling system follows, by system name, so
        // that unmet demand can be measured against the setpoint the schedule requires rather than
        // the one the system aims at, which advanced start moves early
        let mut control_setpoint_system: IndexMap<ArcStr, ControlSetPoint> = Default::default();
        // iterating space_heat_system and space_cool_system in turn as iteration of both would be
        // heterogenous
        for (name, data) in input.space_heat_system.iter().flatten() {
            let ctrl = controls
                .get_with_string(data.control())
                .ok_or_else(|| BuildError::BadControlReference(data.control().to_string()))?;
            if let Some(ctrl) = Option::<ControlSetPoint>::from(ctrl) {
                control_setpoint_system.insert(name.clone(), ctrl);
            }
        }
        for (name, data) in input.space_cool_system.iter().flatten() {
            let ctrl = controls
                .get_with_string(data.control())
                .ok_or_else(|| BuildError::BadControlReference(data.control().to_string()))?;
            if let Some(ctrl) = Option::<ControlSetPoint>::from(ctrl) {
                control_setpoint_system.insert(name.clone(), ctrl);
            }
        }

        let total_floor_area = zones
            .values()
            .map(|zone| zone.area())
            .sum_with_accumulator::<Sum2<_>>();

        // Internal gains is an ordered IndexMap. This is because load shifting behaviours
        // of appliance gains depend on other energy demand in the dwelling at any given time,
        // so depend on the order in which gains are considered by the engine.
        // See check_priority() in apply_appliance_gains_from_input()
        let mut internal_gains = internal_gains_from_input(
            &input.internal_gains,
            total_floor_area,
            simulation_time_iterator.as_ref(),
        )?;

        // setup smart control for loadshifting
        let mut smart_appliance_controls: IndexMap<ArcStr, Arc<SmartApplianceControl>> =
            Default::default();
        for (smart_appliance_name, smart_appliance_data) in &input.smart_appliance_controls {
            // TODO (from Python) - power_timeseries is a redundant input,
            // we could obtain power_timeseries here from the list smartappctrldata['Appliances'],
            // by looking up each string in the list in proj_dict['ApplianceGains'], and
            // summing together the demand schedules of listed items
            // this will require the use of EventApplianceGains.__event_to_schedule()
            // for event based appliance use
            smart_appliance_controls.insert(
                smart_appliance_name.into(),
                SmartApplianceControl::new(
                    &smart_appliance_data.power_timeseries,
                    smart_appliance_data.time_series_step,
                    &simulation_time_iterator,
                    smart_appliance_data.non_appliance_demand_24hr.clone(),
                    smart_appliance_data.battery_24hr.clone(),
                    &energy_supplies,
                    smart_appliance_data.appliances.iter().map_into().collect(),
                )?
                .into(),
            );
        }

        //  Add internal gains from applicances to the internal gains dictionary and
        //  create an energy supply connection for appliances
        // work out order in which to process loadshifting appliances
        apply_appliance_gains_from_input(
            &mut internal_gains,
            &input.appliance_gains,
            &mut energy_supplies,
            total_floor_area,
            &smart_appliance_controls,
            simulation_time_iterator.as_ref(),
        )?;

        let timestep_end_calcs: Arc<RwLock<Vec<HeatSystem>>> = Default::default();

        // Register WWHRS objects for timestep_end calls
        for wwhrs in wwhrs.values() {
            timestep_end_calcs
                .write()
                .push(HeatSystem::WwhrsSystem(wwhrs.clone()));
        }

        // Accumulator for PCM heat batteries that need hydronic charging services
        // connected after all heat_sources_wet are created. Each entry is:
        // (battery_name, charging_source_obj, source_input_data)
        // The charging_source_obj is the mutable HeatBatteryChargingSource dataclass
        // that needs its heat_source_service field set.
        let mut pcm_hydronic_charging_pending: Vec<(
            ArcStr,
            Arc<HeatBatteryChargingSource>,
            HeatBatteryPcmChargingSource,
        )> = Default::default();

        let mut heat_source_wet_boilers: Vec<Arc<RwLock<Boiler>>> = Default::default();

        // Heat batteries record their charging and standby/pump energy on a single energy supply
        // connection rather than the per-service connections used to build CoP denominators.
        // Maps each heat battery name to the connection name(s) carrying that energy, so it can be
        // apportioned across the services the battery supplies in __charging_energy_for_indirect_sources().
        let mut charging_connection_names_for_heat_battery: IndexMap<ArcStr, Vec<ArcStr>> =
            Default::default();

        let mut heat_sources_wet_with_buffer_tank: Vec<ArcStr> = vec![];
        let mechanical_ventilations = infiltration_ventilation.mech_vents();

        let temp_internal_air_prev: Arc<AtomicF64> = Arc::new(AtomicF64::new(
            temp_internal_air_for_zones(&zones, total_volume),
        ));

        let existing_internal_gains_names: Vec<ArcStr> = internal_gains.keys().cloned().collect();

        let mut heat_sources_wet: IndexMap<ArcStr, WetHeatSource> = input
            .heat_source_wet
            .clone()
            .unwrap_or_default()
            .iter()
            .map(|(name, heat_source_wet_details)| {
                let HeatSourceWetDataFromInput {
                    heat_source,
                    internal_gains_from_heat_source_wet,
                    timestep_end_calcs_from_heat_sources,
                    heat_source_wet_boilers: heat_source_wet_boilers_from_heat_source,
                    pcm_hydronic_charging_pending: pcm_hydronic_charging_pending_from_heat_source,
                    add_to_battery_charging_connection_names,
                } = heat_source_wet_from_input(
                    name,
                    (*heat_source_wet_details).clone(),
                    external_conditions.clone(),
                    simulation_time_iterator.clone(),
                    mechanical_ventilations,
                    zones.len(),
                    shareable_fn(&temp_internal_air_prev),
                    &controls,
                    &mut energy_supplies,
                    total_floor_area,
                    &existing_internal_gains_names,
                    output_options.detailed_output_heating_cooling,
                )?;
                // add any internal gains from heat source wet to existing list
                for (name, internal_gains_item) in internal_gains_from_heat_source_wet {
                    internal_gains.insert(name, Gains::Internal(internal_gains_item));
                }

                for timestep_end_calc_heat_source in timestep_end_calcs_from_heat_sources {
                    timestep_end_calcs
                        .write()
                        .push(HeatSystem::WetSystem(timestep_end_calc_heat_source));
                }

                if let HeatSourceWetDetails::HeatPump {
                    buffer_tank: Some(_),
                    ..
                } = heat_source_wet_details
                {
                    heat_sources_wet_with_buffer_tank.push(name.into());
                }

                heat_source_wet_boilers.extend(heat_source_wet_boilers_from_heat_source);

                if let Some(pcm_hydronic_charging_pending_from_heat_source) =
                    pcm_hydronic_charging_pending_from_heat_source
                {
                    pcm_hydronic_charging_pending
                        .extend(pcm_hydronic_charging_pending_from_heat_source);
                }

                if add_to_battery_charging_connection_names {
                    charging_connection_names_for_heat_battery
                        .insert(name.clone(), vec![name.clone()]);
                }

                anyhow::Ok((name.into(), heat_source))
            })
            .collect::<anyhow::Result<IndexMap<_, WetHeatSource>>>()?;

        // Connect hydronic charging services for PCM batteries. This must happen
        // after all heat_sources_wet are created because a PCM battery may
        // reference a heat pump that appears later in the input dict.
        // Sort by dependency order so that if battery B charges battery A,
        // B is connected first. Also detects circular charging dependencies.
        if !pcm_hydronic_charging_pending.is_empty() {
            let dep_graph =
                build_heat_battery_charging_dependency_graph(&pcm_hydronic_charging_pending)?;
            let sorted_names = topological_sort_heat_battery_charging(&dep_graph)?;
            let name_order = sorted_names
                .into_iter()
                .enumerate()
                .map(|(i, name)| (name, i))
                .collect::<IndexMap<_, _>>();
            pcm_hydronic_charging_pending.sort_by_key(|(entry_name, _, _)| name_order[entry_name]);
        }
        for (battery_name, charging_source, src_data) in pcm_hydronic_charging_pending {
            // charging source is always expected to be hydronic here
            let HeatBatteryPcmChargingSource::Hydronic {
                name,
                temp_flow_limit_upper,
                ..
            } = src_data
            else {
                unreachable!("charging source is always expected to be hydronic here")
            };
            let heat_source_wet_name = name.clone();
            let heat_source_wet = heat_sources_wet.get(&heat_source_wet_name).ok_or_else(|| {
                BuildError::BadHeatSourceWetReference(heat_source_wet_name.to_string())
            })?;
            let service_name = format!("{heat_source_wet_name}_pcm_charging: {battery_name}");

            let service: HeatSourceWet = match heat_source_wet {
                WetHeatSource::HeatPump(heat_pump) => {
                    HeatSourceWet::HeatPumpWater(HeatPump::create_service_hot_water(
                        heat_pump.clone(),
                        &service_name,
                        temp_flow_limit_upper,
                        None,
                        charging_source.as_ref().control.clone().into(),
                    )?)
                }
                WetHeatSource::Boiler(boiler) => {
                    HeatSourceWet::WaterRegular(Boiler::create_service_hot_water_regular(
                        boiler.clone(),
                        &service_name,
                        charging_source.as_ref().control.clone().into(),
                    )?)
                }
                WetHeatSource::DirectElectricBoiler(boiler) => HeatSourceWet::WaterRegular(
                    DirectElectricBoiler::create_service_hot_water_regular(
                        boiler.clone(),
                        &service_name,
                        charging_source.as_ref().control.clone().into(),
                    )?,
                ),
                WetHeatSource::HeatBattery(battery) => match battery {
                    HeatBattery::DryCore(battery) => {
                        HeatSourceWet::HeatBatteryHotWater(HeatBatteryWaterService::DryCore(
                            HeatBatteryDryCore::create_service_hot_water_regular(
                                battery.clone(),
                                &service_name,
                                charging_source.as_ref().control.clone().into(),
                            )?,
                        ))
                    }
                    HeatBattery::Pcm(battery) => {
                        HeatSourceWet::HeatBatteryHotWater(HeatBatteryWaterService::Pcm(
                            HeatBatteryPcm::create_service_hot_water_regular(
                                battery.clone(),
                                &service_name,
                                charging_source.as_ref().control.clone().into(),
                            )?,
                        ))
                    }
                },
                WetHeatSource::Hiu(heat_network) => HeatSourceWet::HeatNetworkWaterStorage(
                    HeatNetwork::create_service_hot_water_storage(
                        heat_network.clone(),
                        &service_name,
                        charging_source.as_ref().control.clone().into(),
                    ),
                ),
            };

            // Set the service on the mutable HeatBatteryChargingSource —
            // same object the battery holds, so this establishes the connection
            charging_source
                .as_ref()
                .heat_source_service
                .set(service)
                .expect(
                    "The heat_source_service on this battery should not have already been set.",
                );

            // The wet source records the energy it consumes to charge this battery on the
            // charging service connection, separate from the battery's own connection.
            // Add it so __charging_energy_for_indirect_sources() folds the charging energy
            // into the CoP denominator of every service the battery supplies; otherwise
            // the denominator omits the charging energy and the CoP is implausibly high.
            charging_connection_names_for_heat_battery
                .entry(battery_name)
                .or_default()
                .push(service_name.into());
        }

        // Connection for pre-heated and hot water sources
        let mut energy_supply_conn_names_for_hot_water_source: IndexMap<ArcStr, Vec<ArcStr>> =
            Default::default();

        let mut hot_water_source_name_for_service: IndexMap<ArcStr, ArcStr> = Default::default();
        let mut used_heat_source_names: IndexSet<ArcStr> = Default::default();

        // Track pre-heat sources and WWHRS allocated to ensure single allocation only
        // This is required to avoid double-counting of the saving without significant additional
        // book-keeping code or a complete re-conceptualisation of the water heating calculation,
        // to handle an arrangement which is unlikely to occur in practice
        let mut cold_water_sources_already_allocated: IndexSet<ArcStr> = Default::default();

        // processing pre-heated sources
        let mut pre_heated_water_sources: IndexMap<ArcStr, HotWaterStorageTank> =
            Default::default();

        // Hot water source name -> names of heat batteries that supply it. Used to apportion each
        // battery's charging energy into the HW CoP denominator.
        let mut heat_battery_names_for_hot_water_source: IndexMap<ArcStr, Vec<ArcStr>> =
            Default::default();

        let init_order = {
            let preheated_water_source_dependency_graph =
                build_preheated_water_source_dependency_graph(&input.pre_heated_water_source);
            topological_sort_preheated_water_sources(&preheated_water_source_dependency_graph)?
        };
        for source_name in init_order.iter() {
            let source_details: HotWaterSourceDetails =
                <PreHeatedWaterSourceDetails as Clone>::clone(
                    &input.pre_heated_water_source[source_name],
                )
                .into();
            let HotWaterSourceFromInputData {
                heat_source,
                energy_conn_names,
                preheated_source_names_for_service,
                heat_battery_names_for_hot_water_source:
                    heat_battery_names_found_for_hot_water_source,
            } = hot_water_source_from_input(
                source_name,
                &source_details,
                &cold_water_sources,
                &pre_heated_water_sources,
                &mut heat_sources_wet,
                &wwhrs,
                &controls,
                &mut energy_supplies,
                &diverter_types,
                &mut diverters,
                shareable_fn(&temp_internal_air_prev),
                simulation_time_iterator.clone().as_ref(),
                external_conditions.clone(),
                output_options.detailed_output_heating_cooling,
                &mut used_heat_source_names,
                &mut cold_water_sources_already_allocated,
            )?;
            energy_supply_conn_names_for_hot_water_source
                .insert(source_name.to_string().into(), energy_conn_names);
            if let HotWaterSource::PreHeated(source) = heat_source {
                pre_heated_water_sources.insert(source_name.to_string().into(), source);
            } else {
                return Err(BuildError::PreheatedWaterSourceDidNotReferenceTank);
            }
            hot_water_source_name_for_service.extend(
                preheated_source_names_for_service
                    .into_iter()
                    .map(|(x, y)| (x.as_str().into(), y.as_str().into())),
            );

            heat_battery_names_for_hot_water_source
                .entry(source_name.clone())
                .or_default()
                .extend(heat_battery_names_found_for_hot_water_source);
        }

        let mut hot_water_sources: IndexMap<ArcStr, HotWaterSource> = Default::default();
        for (name, data) in input.hot_water_source.iter() {
            let HotWaterSourceFromInputData {
                heat_source: hot_water_source,
                energy_conn_names: hw_cylinder_conn_names,
                preheated_source_names_for_service: source_names_for_service,
                heat_battery_names_for_hot_water_source:
                    heat_battery_names_found_for_hot_water_source,
            } = hot_water_source_from_input(
                name,
                data,
                &cold_water_sources,
                &pre_heated_water_sources,
                &mut heat_sources_wet,
                &wwhrs,
                &controls,
                &mut energy_supplies,
                &diverter_types,
                &mut diverters,
                shareable_fn(&temp_internal_air_prev),
                simulation_time_iterator.clone().as_ref(),
                external_conditions.clone(),
                output_options.detailed_output_heating_cooling,
                &mut used_heat_source_names,
                &mut cold_water_sources_already_allocated,
            )?;
            hot_water_sources.insert(name.to_string().into(), hot_water_source);
            energy_supply_conn_names_for_hot_water_source
                .insert(name.to_string().into(), hw_cylinder_conn_names);
            hot_water_source_name_for_service.extend(
                source_names_for_service
                    .into_iter()
                    .map(|(x, y)| (x.as_str().into(), y.as_str().into())),
            );

            heat_battery_names_for_hot_water_source
                .entry(name.clone())
                .or_default()
                .extend(heat_battery_names_found_for_hot_water_source);
        }

        let domestic_hot_water_demand = DomesticHotWaterDemand::new(
            &input.hot_water_demand.shower,
            &input.hot_water_demand.bath,
            &input.hot_water_demand.other_water_use,
            &input.hot_water_demand.water_distribution,
            &cold_water_sources,
            &wwhrs,
            &energy_supplies,
            event_schedules,
            hot_water_sources
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
            pre_heated_water_sources.clone(),
        )?;

        let mut heat_system_names_requiring_overvent: Vec<ArcStr> = Default::default();

        let SpaceHeatSystemsData {
            space_heat_systems,
            energy_conn_names_for_systems: energy_supply_conn_names_for_space_heat_systems,
            heat_battery_names_for_space_heat_systems,
        } = input
            .space_heat_system
            .as_ref()
            .map(|system| {
                anyhow::Ok(space_heat_systems_from_input(
                    system,
                    &controls,
                    &mut energy_supplies,
                    simulation_time_iterator.as_ref(),
                    &heat_sources_wet,
                    &mut heat_system_names_requiring_overvent,
                    &heat_system_name_for_zone,
                    &zones,
                    shareable_fn(&temp_internal_air_prev),
                    &heat_sources_wet_with_buffer_tank,
                    external_conditions.clone(),
                    output_options.detailed_output_heating_cooling,
                    temp_internal_air_prev.load(Ordering::SeqCst),
                )?)
            })
            .transpose()?
            .unwrap_or_default();

        let space_cool_systems = input
            .space_cool_system
            .as_ref()
            .map(|system| {
                anyhow::Ok(space_cool_systems_from_input(
                    system,
                    cool_system_name_for_zone
                        .values()
                        .flatten()
                        .map(|s| s.as_ref())
                        .unique()
                        .collect::<Vec<_>>(),
                    &controls,
                    &mut energy_supplies,
                    &simulation_time_iterator,
                )?)
            })
            .transpose()?
            .unwrap_or_default();

        let on_site_generation = input
            .on_site_generation
            .as_ref()
            .map(|on_site_generation| {
                anyhow::Ok(on_site_generation_from_input(
                    on_site_generation,
                    &mut energy_supplies,
                    external_conditions.clone(),
                    &simulation_time_iterator,
                )?)
            })
            .transpose()?
            .unwrap_or_default();

        Ok(Self {
            simulation_time: simulation_time_iterator,
            external_conditions,
            pre_heated_water_sources,
            energy_supplies,
            internal_gains,
            domestic_hot_water_demand,
            r_v_arg: AtomicF64::new(
                input
                    .infiltration_ventilation
                    .vent_opening_ratio_init
                    .unwrap_or(1.), // default to 1 if unspecified
            ),
            #[cfg(test)]
            wwhrs,
            ventilation: infiltration_ventilation,
            zones,
            energy_supply_conn_unmet_demand_zone,
            heat_system_name_for_zone,
            cool_system_name_for_zone,
            total_floor_area,
            total_volume,
            heat_sources_wet,
            hot_water_sources,
            heat_sources_wet_with_buffer_tank,
            heat_source_wet_boilers,
            charging_connection_names_for_heat_battery,
            heat_battery_names_for_hot_water_source,
            heat_battery_names_for_space_heat_systems,
            space_heat_systems,
            space_cool_systems,
            on_site_generation,
            diverters,
            control_setpoint_system,
            required_vent_data,
            energy_supply_conn_names_for_hot_water_source,
            energy_supply_conn_names_for_space_heat_systems,
            hotwatersource_name_for_heatsourcewet_service: hot_water_source_name_for_service,
            timestep_end_calcs,
            initial_loop: AtomicBool::new(false),
            detailed_output_heating_cooling: output_options.detailed_output_heating_cooling,
            vent_adjust_control,
            temp_internal_air_prev,
            smart_appliance_controls,
            input,
            obscure_error_reporter,
        })
    }

    pub fn total_floor_area(&self) -> f64 {
        self.total_floor_area
    }

    /// Calculate the total heat capacity normalised for floor area
    pub fn calc_hcp(&self) -> f64 {
        // TODO (from Python) party walls and solid doors should be exluded according to SAP spec - if party walls are
        // assumed to be ZTU building elements this could be set to zero?
        let total_heat_capacity = self
            .zones
            .values()
            .map(|zone| zone.total_heat_capacity())
            .sum::<f64>();

        total_heat_capacity / self.total_floor_area
    }

    /// Calculate the heat loss form factor, defined as exposed area / floor area
    pub(crate) fn calc_hlff(&self) -> f64 {
        let total_heat_loss_area = self
            .zones
            .values()
            .map(|zone| zone.total_heat_loss_area())
            .sum::<f64>();

        total_heat_loss_area / self.total_floor_area
    }

    fn update_temp_internal_air(&self) {
        self.temp_internal_air_prev.store(
            temp_internal_air_for_zones(&self.zones, self.total_volume),
            Ordering::SeqCst,
        );
    }

    /// Return the volume-weighted average internal air temperature from the previous timestep
    /// Some parts of the calculation rely on the whole-dwelling internal air
    /// temperature before it has been calculated for the current timestep, so
    /// we use the air temperature calculated in the previous timestep as an
    /// approximation. Note that this returns a stored value rather than
    /// calculating from the internal air temperature of each Zone object,
    /// because this function may be called after the temperatures of some Zone
    /// objects have been updated for the current timestep but before the
    /// temperatures of other Zone objects have been updated, which would be
    /// inconsistent.
    fn temp_internal_air_prev_timestep(&self) -> f64 {
        self.temp_internal_air_prev.load(Ordering::SeqCst)
    }

    /// Calculate the losses in the buffer tank
    fn calc_internal_gains_buffer_tank(&self) -> f64 {
        self.heat_sources_wet_with_buffer_tank
            .iter()
            .map(
                |heat_source_name| match self.heat_sources_wet.get(heat_source_name) {
                    Some(heat_source) => match heat_source {
                        WetHeatSource::HeatPump(heat_pump) => heat_pump.lock().buffer_int_gains(),
                        _ => unreachable!(),
                    },
                    None => 0.,
                },
            )
            .sum::<f64>()
    }

    /// Return the internal gains from boilers from pilot light demand
    fn calc_internal_gains_boilers(&self) -> f64 {
        self.heat_source_wet_boilers
            .iter()
            .map(|boiler| boiler.read().internal_gains())
            .sum()
    }

    /// Calculate the losses/gains in the MVHR ductwork, in Watts
    fn calc_internal_gains_ductwork(&self, simulation_time: Timestep) -> f64 {
        let temp_outdoor_air = self.external_conditions.air_temp(simulation_time);
        let temp_indoor_air = self.temp_internal_air_prev_timestep();

        self.ventilation
            .calc_internal_gains_ductwork(temp_outdoor_air, temp_indoor_air)
    }

    fn space_heat_internal_gains_for_zone(
        &self,
        zone: &Zone,
        gains_internal_dhw_on_site_generation: f64,
        gains_internal_hb: f64,
        internal_gains_ductwork_per_m3: f64,
        gains_internal_buffer_tank: f64,
        gains_internal_boilers: f64,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        // Initialise to dhw internal gains split proportionally to zone floor area
        let mut gains_internal_zone = (gains_internal_buffer_tank
            + gains_internal_dhw_on_site_generation
            + gains_internal_hb
            + gains_internal_boilers)
            * zone.area()
            / self.total_floor_area;

        for internal_gains in self.internal_gains.values() {
            gains_internal_zone += internal_gains.total_internal_gain_in_w(zone.area(), simtime)?;
        }

        // Add total gains from all ventilation ductwork (calculated previously)
        gains_internal_zone += internal_gains_ductwork_per_m3 * zone.volume();

        // Add gains from ventilation fans (also calculates elec demand from fans)
        // TODO (from Python) Remove the branch on the type of ventilation (find a better way)
        let mech_vents = self.ventilation.mech_vents();
        for mech_vent in mech_vents.iter() {
            gains_internal_zone +=
                mech_vent.fans(zone.volume(), self.total_volume, None, simtime)?;
        }

        Ok(gains_internal_zone)
    }

    /// Look up relevant heating and cooling systems for the specified zone
    fn heat_cool_systems_for_zone(
        &self,
        z_name: &str,
        simtime: Timestep,
    ) -> anyhow::Result<HeatCoolSystemsForZone> {
        let SetpointsAndConvectiveFractions {
            temp_setpnt_heat: temp_setpnt_heat_system,
            temp_setpnt_cool: temp_setpnt_cool_system,
            frac_convective_heat: frac_convective_heat_system,
            frac_convective_cool: frac_convective_cool_system,
        } = self.setpoints_and_convective_fractions(
            &self.heat_system_name_for_zone[z_name],
            &self.cool_system_name_for_zone[z_name],
            simtime,
        )?;

        // Sort heating and cooling systems by setpoint (highest first for
        // heating, lowest first for cooling)
        // In the event of two systems having the same setpoint, the one
        // listed first by the user takes priority
        let h_name_list_sorted: Vec<ArcStr> = temp_setpnt_heat_system
            .iter()
            .sorted_by(|a, b| OrderedFloat(*a.1).cmp(&OrderedFloat(*b.1)).reverse())
            .map(|x| x.0.into())
            .collect();
        let c_name_list_sorted: Vec<ArcStr> = temp_setpnt_cool_system
            .iter()
            .sorted_by(|a, b| OrderedFloat(*a.1).cmp(&OrderedFloat(*b.1)))
            .map(|x| x.0.into())
            .collect();

        Ok(HeatCoolSystemsForZone {
            h_sorted_names: h_name_list_sorted,
            c_sorted_names: c_name_list_sorted,
            setpoints_and_convective_fractions: SetpointsAndConvectiveFractions {
                temp_setpnt_heat: temp_setpnt_heat_system,
                temp_setpnt_cool: temp_setpnt_cool_system,
                frac_convective_heat: frac_convective_heat_system,
                frac_convective_cool: frac_convective_cool_system,
            },
        })
    }

    fn setpoints_and_convective_fractions(
        &self,
        h_name_list: &[ArcStr],
        c_name_list: &[ArcStr],
        simtime: Timestep,
    ) -> anyhow::Result<SetpointsAndConvectiveFractions> {
        let mut frac_convective_heat: IndexMap<ArcStr, f64> = Default::default();
        let mut frac_convective_cool: IndexMap<ArcStr, f64> = Default::default();
        let mut temp_setpnt_heat: IndexMap<ArcStr, f64> = Default::default();
        let mut temp_setpnt_cool: IndexMap<ArcStr, f64> = Default::default();

        for h_name in h_name_list {
            match h_name {
                h_name if h_name.is_empty() => {
                    frac_convective_heat.insert(h_name.into(), 1.0);
                    temp_setpnt_heat.insert(h_name.into(), TEMP_SETPNT_HEAT_NONE);
                }
                h_name => {
                    let space_heat_system = self.space_heat_systems.get(h_name).unwrap().lock();
                    frac_convective_heat
                        .insert(h_name.into(), space_heat_system.frac_convective(simtime));
                    temp_setpnt_heat.insert(
                        h_name.into(),
                        space_heat_system
                            .temp_setpnt(simtime)
                            .unwrap_or(TEMP_SETPNT_HEAT_NONE),
                    );
                }
            }
        }

        for c_name in c_name_list {
            match c_name {
                c_name if c_name.is_empty() => {
                    frac_convective_cool.insert(c_name.clone(), 1.0);
                    temp_setpnt_cool.insert(c_name.clone(), TEMP_SETPNT_COOL_NONE);
                }
                c_name => {
                    let space_cool_system = self.space_cool_systems.get(c_name).unwrap();
                    frac_convective_cool
                        .insert(c_name.clone(), space_cool_system.frac_convective());
                    temp_setpnt_cool.insert(
                        c_name.clone(),
                        space_cool_system
                            .temp_setpnt(simtime)
                            .unwrap_or(TEMP_SETPNT_COOL_NONE),
                    );
                }
            }
        }

        Ok(SetpointsAndConvectiveFractions {
            temp_setpnt_heat,
            temp_setpnt_cool,
            frac_convective_heat,
            frac_convective_cool,
        })
    }

    fn gains_heat_cool(
        &self,
        delta_t_h: f64,
        hc_output_convective: &IndexMap<ArcStr, f64>,
        hc_output_radiative: &IndexMap<ArcStr, f64>,
    ) -> (f64, f64) {
        let gains_heat_cool_convective = hc_output_convective
            .values()
            .copied()
            .sum_with_accumulator::<Sum2<_>>()
            * WATTS_PER_KILOWATT as f64
            / delta_t_h;
        let gains_heat_cool_radiative = hc_output_radiative
            .values()
            .copied()
            .sum_with_accumulator::<Sum2<_>>()
            * WATTS_PER_KILOWATT as f64
            / delta_t_h;

        (gains_heat_cool_convective, gains_heat_cool_radiative)
    }

    /// Calculate the incoming air changes per hour
    /// initial_p_z_ref_guess is used for calculation in first timestep.
    /// Later timesteps use the previous timesteps p_z_ref of max and min ACH ,respective to calc.
    fn calc_air_changes_per_hour(
        &self,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_int_air: f64,
        temp_ext_air: f64,
        r_v_arg: f64,
        r_w_arg: Option<f64>,
        initial_p_z_ref_guess: f64,
        reporting_flag: ReportingFlag,
        internal_pressure_window: &mut IndexMap<ReportingFlag, f64>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let current_internal_pressure_window = if self.initial_loop.load(Ordering::SeqCst) {
            self.ventilation.calculate_internal_reference_pressure(
                initial_p_z_ref_guess,
                wind_speed,
                wind_direction,
                temp_int_air,
                temp_ext_air,
                r_v_arg,
                r_w_arg,
                simtime,
            )?
        } else {
            self.ventilation.calculate_internal_reference_pressure(
                internal_pressure_window[&reporting_flag],
                wind_speed,
                wind_direction,
                temp_int_air,
                temp_ext_air,
                r_v_arg,
                r_w_arg,
                simtime,
            )?
        };

        internal_pressure_window.insert(reporting_flag, current_internal_pressure_window);

        let incoming_air_flow = self.ventilation.incoming_air_flow(
            current_internal_pressure_window,
            wind_speed,
            wind_direction,
            temp_int_air,
            temp_ext_air,
            r_v_arg,
            r_w_arg,
            Some(reporting_flag),
            Some(true),
            simtime,
        )?;

        Ok(incoming_air_flow / self.total_volume)
    }

    /// Get minimum output for each heating/cooling system in the specified zone
    fn heat_cool_system_output_min(
        &self,
        h_name_list_sorted_zone: &IndexMap<ArcStr, Vec<ArcStr>>,
        c_name_list_sorted_zone: &IndexMap<ArcStr, Vec<ArcStr>>,
        frac_convective_heat_zone_system: &IndexMap<ArcStr, IndexMap<ArcStr, f64>>,
        frac_convective_cool_zone_system: &IndexMap<ArcStr, IndexMap<ArcStr, f64>>,
        z_name: &str,
        timestep: Timestep,
    ) -> anyhow::Result<HeatCoolOutputs> {
        let h_output_min: IndexMap<ArcStr, f64> = h_name_list_sorted_zone[z_name]
            .iter()
            .filter(|&h_name| !h_name.is_empty()) // we need to exclude the empty string as it stands for None (yes, we're stringly typing this)
            .map(|h_name| -> anyhow::Result<(ArcStr, f64)> {
                Ok((
                    h_name.into(),
                    self.space_heat_systems
                        .get(h_name)
                        .unwrap()
                        .lock()
                        .energy_output_min(timestep)?,
                ))
            })
            .try_collect()?;
        let c_output_min = c_name_list_sorted_zone[z_name]
            .iter()
            .filter(|&c_name| !c_name.is_empty()) // we need to exclude the empty string as it stands for None (yes, we're stringly typing this)
            .map(|c_name| {
                (
                    c_name.into(),
                    self.space_cool_systems
                        .get(c_name)
                        .unwrap()
                        .energy_output_min(),
                )
            })
            .collect::<IndexMap<_, _>>();

        let mut hc_output_min = h_output_min.clone();
        hc_output_min.extend(c_output_min);
        hc_output_min.extend(IndexMap::from([("".into(), 0.0)])); // empty string used here as equivalent of None in Python

        let mut frac_convective_system = frac_convective_heat_zone_system[z_name].clone();
        frac_convective_system.extend(frac_convective_cool_zone_system[z_name].clone());

        let hc_output_convective = h_name_list_sorted_zone[z_name]
            .iter()
            .chain(c_name_list_sorted_zone[z_name].iter())
            .map(|hc_name| {
                (
                    hc_name.clone(),
                    hc_output_min[hc_name] * frac_convective_system[hc_name],
                )
            })
            .collect::<IndexMap<_, _>>();
        let hc_output_radiative = h_name_list_sorted_zone[z_name]
            .iter()
            .chain(c_name_list_sorted_zone[z_name].iter())
            .map(|hc_name| {
                (
                    hc_name.clone(),
                    hc_output_min[hc_name] - hc_output_convective[hc_name],
                )
            })
            .collect::<IndexMap<_, _>>();

        Ok(HeatCoolOutputs {
            hc_output_convective,
            hc_output_radiative,
            hc_output_min,
        })
    }

    /// Calculate space heating demand, heating system output and temperatures
    ///
    /// Arguments:
    /// * `delta_t_h` - calculation timestep, in hours
    /// * `gains_internal_dhw_on_site_generation` - internal gains from hot water system and on site generation for this timestep, in W
    /// * `gains_internal_hb` - internal gains from central heat battery systems for this timestep, in W
    fn calc_space_heating(
        &self,
        delta_t_h: f64,
        gains_internal_dhw_on_site_generation: f64,
        gains_internal_hb: f64,
        internal_pressure_window: &mut IndexMap<ReportingFlag, f64>,
        simtime: Timestep,
    ) -> anyhow::Result<SpaceHeatingCalculation> {
        let wind_speed = self.external_conditions.wind_speed(simtime);
        let wind_direction = self.external_conditions.wind_direction(simtime);
        let temp_ext_air = self.external_conditions.air_temp(simtime);
        let temp_int_air = self.temp_internal_air_prev_timestep();
        let (ach_min, ach_max) = self.vent_adjust_control.setpnt(simtime);
        // Calculate timestep in seconds
        let delta_t = delta_t_h * SECONDS_PER_HOUR as f64;

        let internal_gains_ductwork = self.calc_internal_gains_ductwork(simtime);
        let internal_gains_ductwork_per_m3 = internal_gains_ductwork / self.total_volume;

        let internal_gains_buffer_tank = self.calc_internal_gains_buffer_tank();

        let internal_gains_boilers = self.calc_internal_gains_boilers();

        // Adjust vent position if required to attempt to meet min or max ach
        self.r_v_arg.store(
            self.ventilation.find_r_v_arg_within_bounds(
                ach_min,
                ach_max,
                self.r_v_arg.load(Ordering::SeqCst),
                wind_speed,
                wind_direction,
                temp_int_air,
                temp_ext_air,
                Some(0.),
                0.,
                None,
                simtime,
            )?,
            Ordering::SeqCst,
        );

        // Windows shut
        let ach_windows_shut = self.calc_air_changes_per_hour(
            wind_speed,
            wind_direction,
            temp_int_air,
            temp_ext_air,
            self.r_v_arg.load(Ordering::SeqCst),
            Some(0.),
            0.,
            ReportingFlag::Min,
            internal_pressure_window,
            simtime,
        )?;

        // Windows fully open
        let ach_windows_open = self.calc_air_changes_per_hour(
            wind_speed,
            wind_direction,
            temp_int_air,
            temp_ext_air,
            self.r_v_arg.load(Ordering::SeqCst),
            Some(1.),
            0.,
            ReportingFlag::Max,
            internal_pressure_window,
            simtime,
        )?;

        // To indicate the future loop should involve the p_Z_ref from previous calc
        self.initial_loop.store(false, Ordering::SeqCst);

        let ach_target = if let Some(required_vent_data) = self.required_vent_data.as_ref() {
            let ach_target = required_vent_data.schedule[simtime.time_series_idx(
                required_vent_data.start_day,
                required_vent_data.time_series_step,
            )];

            ach_windows_shut.max(ach_target.min(ach_windows_open))
        } else {
            ach_windows_shut
        };

        let mut gains_internal_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut gains_solar_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut h_name_list_sorted_zone: IndexMap<ArcStr, Vec<ArcStr>> = Default::default();
        let mut c_name_list_sorted_zone: IndexMap<ArcStr, Vec<ArcStr>> = Default::default();
        let mut temp_setpnt_heat_zone_system: IndexMap<ArcStr, IndexMap<ArcStr, f64>> =
            Default::default();
        let mut temp_setpnt_cool_zone_system: IndexMap<ArcStr, IndexMap<ArcStr, f64>> =
            Default::default();
        let mut frac_convective_heat_zone_system: IndexMap<ArcStr, IndexMap<ArcStr, f64>> =
            Default::default();
        let mut frac_convective_cool_zone_system: IndexMap<ArcStr, IndexMap<ArcStr, f64>> =
            Default::default();
        let mut ach_cooling_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut ach_to_trigger_heating_zone: IndexMap<ArcStr, Option<f64>> = Default::default();
        let mut internal_air_temp: IndexMap<ArcStr, f64> = Default::default();
        let mut operative_temp: IndexMap<ArcStr, f64> = Default::default();
        let mut space_heat_demand_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut space_cool_demand_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut space_heat_demand_unmet_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut space_cool_demand_unmet_zone: IndexMap<ArcStr, f64> = Default::default();
        let mut space_heat_provided_system: IndexMap<ArcStr, f64> = Default::default();
        let mut space_cool_provided_system: IndexMap<ArcStr, f64> = Default::default();
        let mut heat_balance_map: IndexMap<ArcStr, Option<HeatBalance>> = Default::default();

        // Average supply temperature
        let avg_air_supply_temp = self.external_conditions.air_temp(simtime);

        for (z_name, zone) in self.zones.iter() {
            // Calculate internal and solar gains
            gains_internal_zone.insert(
                z_name.into(),
                self.space_heat_internal_gains_for_zone(
                    zone,
                    gains_internal_dhw_on_site_generation,
                    gains_internal_hb,
                    internal_gains_ductwork_per_m3,
                    internal_gains_buffer_tank,
                    internal_gains_boilers,
                    simtime,
                )?,
            );
            gains_solar_zone.insert(z_name.into(), zone.gains_solar(simtime));

            // Get heating and cooling characteristics for the current zone
            let HeatCoolSystemsForZone {
                h_sorted_names: h_name_list_sorted_zone_current,
                c_sorted_names: c_name_list_sorted_zone_current,
                setpoints_and_convective_fractions:
                    SetpointsAndConvectiveFractions {
                        temp_setpnt_heat: temp_setpnt_heat_zone_system_current,
                        temp_setpnt_cool: temp_setpnt_cool_zone_system_current,
                        frac_convective_heat: frac_convective_heat_zone_system_current,
                        frac_convective_cool: frac_convective_cool_zone_system_current,
                    },
            } = self.heat_cool_systems_for_zone(z_name, simtime)?;

            h_name_list_sorted_zone.insert(z_name.into(), h_name_list_sorted_zone_current);
            c_name_list_sorted_zone.insert(z_name.into(), c_name_list_sorted_zone_current);
            temp_setpnt_heat_zone_system
                .insert(z_name.into(), temp_setpnt_heat_zone_system_current);
            temp_setpnt_cool_zone_system
                .insert(z_name.into(), temp_setpnt_cool_zone_system_current);
            frac_convective_heat_zone_system
                .insert(z_name.into(), frac_convective_heat_zone_system_current);
            frac_convective_cool_zone_system
                .insert(z_name.into(), frac_convective_cool_zone_system_current);

            // Calculate space heating demand based on highest-priority systems,
            // assuming no output from any other systems

            let (
                space_heat_demand_zone_current,
                space_cool_demand_zone_current,
                ach_cooling_zone_current,
                ach_to_trigger_heating_zone_current,
            ) = zone.space_heat_cool_demand(
                delta_t_h,
                temp_ext_air,
                gains_internal_zone[z_name],
                gains_solar_zone[z_name],
                frac_convective_heat_zone_system[z_name][&h_name_list_sorted_zone[z_name][0]],
                frac_convective_cool_zone_system[z_name][&c_name_list_sorted_zone[z_name][0]],
                temp_setpnt_heat_zone_system[z_name][&h_name_list_sorted_zone[z_name][0]],
                temp_setpnt_cool_zone_system[z_name][&c_name_list_sorted_zone[z_name][0]],
                avg_air_supply_temp,
                None,
                None,
                AirChangesPerHourArgument::TargetAndWindowsOpen {
                    ach_target,
                    ach_windows_open,
                },
                simtime,
            )?;

            space_heat_demand_zone.insert(z_name.into(), space_heat_demand_zone_current);
            space_cool_demand_zone.insert(z_name.into(), space_cool_demand_zone_current);
            ach_cooling_zone.insert(z_name.into(), ach_cooling_zone_current);
            ach_to_trigger_heating_zone.insert(z_name.into(), ach_to_trigger_heating_zone_current);
        }

        // Ventilation required, including for cooling
        let is_heating_demand = space_heat_demand_zone.values().any(|&demand| demand > 0.0);
        let is_cooling_demand = space_cool_demand_zone.values().any(|&demand| demand < 0.0);

        let ach_cooling = if is_heating_demand {
            // Do not open windows any further than required for ventilation
            // requirement if there is any heating demand in any zone
            ach_target
        } else if is_cooling_demand {
            let ach_cooling = ach_target;

            // In this case, will need to recalculate space cooling demand for
            // each zone, this time assuming no window opening for all zones
            // TODO (from Python) There might be a way to make this more efficient and reduce
            //      the number of times the heat balance solver has to run, but
            //      this would require a wider refactoring of the zone module's
            //      space_heat_cool_demand function
            for (z_name, zone) in self.zones.iter() {
                let (space_heat_demand_zone_current, space_cool_demand_zone_current, _, _) = zone
                    .space_heat_cool_demand(
                    delta_t_h,
                    temp_ext_air,
                    gains_internal_zone[z_name],
                    gains_solar_zone[z_name],
                    frac_convective_heat_zone_system[z_name][&h_name_list_sorted_zone[z_name][0]],
                    frac_convective_cool_zone_system[z_name][&c_name_list_sorted_zone[z_name][0]],
                    temp_setpnt_heat_zone_system[z_name][&h_name_list_sorted_zone[z_name][0]],
                    temp_setpnt_cool_zone_system[z_name][&c_name_list_sorted_zone[z_name][0]],
                    avg_air_supply_temp,
                    None,
                    None,
                    AirChangesPerHourArgument::Cooling { ach_cooling },
                    simtime,
                )?;
                space_heat_demand_zone.insert(z_name.into(), space_heat_demand_zone_current);
                space_cool_demand_zone.insert(z_name.into(), space_cool_demand_zone_current);
            }

            ach_cooling
        } else {
            // Subject to the above/below limits, take the maximum required window
            // opening from across all the zones
            let mut ach_cooling = *ach_cooling_zone
                .values()
                .max_by(|a, b| a.total_cmp(b))
                .unwrap();

            // Do not open windows to an extent where it would cause any zone
            // temperature to fall below the heating setpoint for that zone
            let ach_to_trigger_heating_list: Vec<f64> = ach_to_trigger_heating_zone
                .values()
                .filter_map(|x| *x)
                .collect();
            if !ach_to_trigger_heating_list.is_empty() {
                ach_cooling = ach_to_trigger_heating_list
                    .iter()
                    .max_by(|a, b| a.total_cmp(b).reverse())
                    .unwrap()
                    .min(ach_cooling);
            }

            // Do not reduce air change rate below ventilation requirement even
            // if it would help with temperature regulation

            ach_cooling.max(ach_target)
        };

        // Calculate heating/cooling system response and temperature achieved in each zone.
        // self.zones is held in the declared processing order, so when a heat source is
        // shared between zones and cannot meet their combined demand, the zone taking priority
        // on the limited output is an explicit choice rather than a consequence of input order.
        for (z_name, zone) in self.zones.iter() {
            let z_name = z_name.as_ref();
            {
                let c_name_list_hashset = c_name_list_sorted_zone[z_name]
                    .iter()
                    .filter(|name| !name.is_empty()) // Ignore the "" placeholder to ensure zones with no system don't trigger the uniqueness error
                    .collect::<IndexSet<_>>();
                let h_name_list_hashset = h_name_list_sorted_zone[z_name]
                    .iter()
                    .filter(|name| !name.is_empty()) // Ignore the "" placeholder to ensure zones with no system don't trigger the uniqueness error
                    .collect::<IndexSet<_>>();
                let intersection = h_name_list_hashset
                    .intersection(&c_name_list_hashset)
                    .collect::<Vec<_>>();
                if !intersection.is_empty() {
                    bail!("All heating and cooling systems must have unique names")
                };
            }

            // Initialise system outputs to minimum output for each heating and cooling system
            let HeatCoolOutputs {
                mut hc_output_convective,
                mut hc_output_radiative,
                hc_output_min,
            } = self.heat_cool_system_output_min(
                &h_name_list_sorted_zone,
                &c_name_list_sorted_zone,
                &frac_convective_heat_zone_system,
                &frac_convective_cool_zone_system,
                z_name,
                simtime,
            )?;
            let mut space_heat_demand_zone_system = h_name_list_sorted_zone[z_name]
                .iter()
                .map(|h_name| (h_name.clone(), 0.0))
                .collect::<IndexMap<_, _>>();
            let mut space_cool_demand_zone_system = c_name_list_sorted_zone[z_name]
                .iter()
                .map(|c_name| (c_name.clone(), 0.0))
                .collect::<IndexMap<_, _>>();
            let mut space_heat_provided_zone_system = h_name_list_sorted_zone[z_name]
                .iter()
                .map(|h_name| (h_name.clone(), 0.0))
                .collect::<IndexMap<_, _>>();
            let mut space_cool_provided_zone_system = c_name_list_sorted_zone[z_name]
                .iter()
                .map(|c_name| (c_name.clone(), 0.0))
                .collect::<IndexMap<_, _>>();

            let mut h_idx: usize = 0;
            let mut c_idx: usize = 0;

            while h_idx < h_name_list_sorted_zone[z_name].len()
                && c_idx < c_name_list_sorted_zone[z_name].len()
            {
                let h_name = &h_name_list_sorted_zone[z_name][h_idx].clone();
                let c_name = &c_name_list_sorted_zone[z_name][c_idx].clone();
                let frac_convective_heat = frac_convective_heat_zone_system[z_name][h_name];
                let frac_convective_cool = frac_convective_cool_zone_system[z_name][c_name];
                let temp_setpnt_heat = temp_setpnt_heat_zone_system[z_name][h_name];
                let temp_setpnt_cool = temp_setpnt_cool_zone_system[z_name][c_name];

                // Calculate space heating/cooling demand, accounting for any
                // output from systems (either output already calculated for
                // higher-priority systems, or min output of current or
                // lower-priority systems).
                let (gains_heat_cool_convective, gains_heat_cool_radiative) =
                    self.gains_heat_cool(delta_t_h, &hc_output_convective, &hc_output_radiative);
                let (space_heating_required, space_cooling_required): (bool, bool) = if relative_eq!(
                    gains_heat_cool_convective,
                    0.0,
                    epsilon = 1e-10,
                    max_relative = 1e-9
                ) && relative_eq!(
                    gains_heat_cool_radiative,
                    0.0,
                    epsilon = 1e-10,
                    max_relative = 1e-9
                ) {
                    // If there is no output from any systems, then don't need to
                    // calculate demand again
                    space_heat_demand_zone_system
                        .insert(h_name.into(), space_heat_demand_zone[z_name]);
                    space_cool_demand_zone_system
                        .insert(c_name.into(), space_cool_demand_zone[z_name]);

                    (
                        space_heat_demand_zone_system[h_name] > 0.0,
                        space_cool_demand_zone_system[c_name] < 0.0,
                    )
                } else {
                    let (
                        space_heat_demand_zone_system_current,
                        space_cool_demand_zone_system_current,
                        ach_cooling_zone_current,
                        _,
                    ) = zone.space_heat_cool_demand(
                        delta_t_h,
                        temp_ext_air,
                        gains_internal_zone[z_name],
                        gains_solar_zone[z_name],
                        frac_convective_heat,
                        frac_convective_cool,
                        temp_setpnt_heat,
                        temp_setpnt_cool,
                        avg_air_supply_temp,
                        Some(gains_heat_cool_convective),
                        Some(gains_heat_cool_radiative),
                        AirChangesPerHourArgument::Cooling { ach_cooling },
                        simtime,
                    )?;
                    space_heat_demand_zone_system
                        .insert(h_name.into(), space_heat_demand_zone_system_current);
                    space_cool_demand_zone_system
                        .insert(c_name.into(), space_cool_demand_zone_system_current);
                    ach_cooling_zone.insert(z_name.into(), ach_cooling_zone_current);

                    // Record whether heating or cooling is genuinely required
                    // from the residual demand calculated above, before adding
                    // the minimum output back on. The residual demand is the
                    // reliable indicator: when the minimum (coasting) output is
                    // negative, the total below can be at or below zero while
                    // heating is still required.
                    let space_heating_required = space_heat_demand_zone_system_current > 0.0;
                    let space_cooling_required = space_cool_demand_zone_system_current < 0.0;

                    // Space heating/cooling demand calculated above already assumes
                    // minimum output from all systems, so we need to add this on
                    // for the current system. If minimum output is enough to meet
                    // demand, then demand calculated above will be zero. This is
                    // okay because calling the demand_energy function for the
                    // heating/cooling system later with an input of zero will still
                    // result in the minimum output being provided.
                    if space_heat_demand_zone_system[h_name] > 0. {
                        space_heat_demand_zone_system[h_name] += hc_output_min[h_name]
                    } else if space_cool_demand_zone_system[c_name] < 0. {
                        space_cool_demand_zone_system[c_name] += hc_output_min[c_name]
                    }

                    (space_heating_required, space_cooling_required)
                };

                // If any heating systems potentially require overventilation,
                // calculate running time and throughput factor for current service
                // based on space heating demand assuming only overventilation
                // required for DHW

                // NB. there is a large chunk of Python in the upstream code here that is commented out there currently, so not brought over

                // Calculate heating/cooling provided. The decision to run the
                // system is driven by whether heating/cooling is required (the
                // residual demand), not by the total output passed in, which can
                // oppose the demand sign when the minimum (coasting) output does:
                // at or below zero for heating, or at or above zero for cooling
                // (where demand is negative by convention).
                if space_heating_required {
                    space_heat_provided_zone_system.insert(
                        h_name.into(),
                        self.space_heat_systems[h_name]
                            .lock()
                            .demand_energy(space_heat_demand_zone_system[h_name], simtime)?,
                    );
                    hc_output_convective.insert(
                        h_name.into(),
                        space_heat_provided_zone_system[h_name] * frac_convective_heat,
                    );
                    hc_output_radiative.insert(
                        h_name.into(),
                        space_heat_provided_zone_system[h_name] * (1.0 - frac_convective_heat),
                    );
                    // If heating has been provided, then next iteration of loop
                    // should use next-priority heating system
                    h_idx += 1;
                }
                if space_cooling_required {
                    space_cool_provided_zone_system.insert(
                        c_name.into(),
                        self.space_cool_systems[c_name]
                            .demand_energy(space_cool_demand_zone_system[c_name], simtime),
                    );
                    hc_output_convective.insert(
                        c_name.into(),
                        space_cool_provided_zone_system[c_name] * frac_convective_cool,
                    );
                    hc_output_radiative.insert(
                        c_name.into(),
                        space_cool_provided_zone_system[c_name] * (1.0 - frac_convective_cool),
                    );
                    // If cooling has been provided, then next iteration of loop
                    // should use next-priority cooling system
                    c_idx += 1;
                }

                // Terminate loop if there is no more demand
                if !space_heating_required && !space_cooling_required {
                    break;
                }
            }

            // Call any remaining heating and cooling systems requesting their
            // minimum output, so a system not required this timestep coasts
            // rather than actively delivering output the zone did not ask for.
            // A negative minimum (an emitter below room temperature) is heat the
            // emitter genuinely draws from the zone; a positive minimum is the
            // passive output a coasting emitter sheds or a storage heater
            // discharges. Each system meets a request equal to its own minimum
            // by coasting, so none runs its active solver.
            for h_name in h_name_list_sorted_zone[z_name][h_idx..].iter() {
                let frac_convective_heat = frac_convective_heat_zone_system[z_name][h_name];
                space_heat_provided_zone_system.insert(
                    h_name.into(),
                    if !h_name.is_empty() {
                        self.space_heat_systems[h_name]
                            .lock()
                            .demand_energy(hc_output_min[h_name], simtime)?
                    } else {
                        0.0
                    },
                );
                hc_output_convective.insert(
                    h_name.into(),
                    space_heat_provided_zone_system[h_name] * frac_convective_heat,
                );
                hc_output_radiative.insert(
                    h_name.into(),
                    space_heat_provided_zone_system[h_name] * (1.0 - frac_convective_heat),
                );
            }
            for c_name in c_name_list_sorted_zone[z_name][c_idx..].iter() {
                let frac_convective_cool = frac_convective_cool_zone_system[z_name][c_name];
                space_cool_provided_zone_system.insert(
                    c_name.into(),
                    if !c_name.is_empty() {
                        self.space_cool_systems[c_name]
                            .demand_energy(hc_output_min[c_name], simtime)
                    } else {
                        0.0
                    },
                );
                hc_output_convective.insert(
                    c_name.into(),
                    space_cool_provided_zone_system[c_name] * frac_convective_cool,
                );
                hc_output_radiative.insert(
                    c_name.into(),
                    space_cool_provided_zone_system[c_name] * (1.0 - frac_convective_cool),
                );
            }
            // Calculate unmet demand
            let (space_heat_demand_unmet_zone_current, space_cool_demand_unmet_zone_current) = self
                .unmet_demand(
                    delta_t_h,
                    temp_ext_air,
                    z_name,
                    zone,
                    gains_internal_zone[z_name],
                    gains_solar_zone[z_name],
                    &frac_convective_heat_zone_system[z_name],
                    &frac_convective_cool_zone_system[z_name],
                    &h_name_list_sorted_zone[z_name],
                    &c_name_list_sorted_zone[z_name],
                    &hc_output_convective,
                    &hc_output_radiative,
                    ach_windows_open,
                    ach_target,
                    avg_air_supply_temp,
                    simtime,
                )?;
            space_heat_demand_unmet_zone
                .insert(z_name.into(), space_heat_demand_unmet_zone_current);
            space_cool_demand_unmet_zone
                .insert(z_name.into(), space_cool_demand_unmet_zone_current);

            // Sum heating gains (+ve) and cooling gains (-ve) and convert from kWh to W
            let hc_output_convective_total = hc_output_convective
                .values()
                .copied()
                .sum_with_accumulator::<Sum2<_>>();
            let hc_output_radiative_total = hc_output_radiative
                .values()
                .copied()
                .sum_with_accumulator::<Sum2<_>>();

            let gains_heat_cool = (hc_output_convective_total + hc_output_radiative_total)
                * WATTS_PER_KILOWATT as f64
                / delta_t_h;

            // Clamp FP cancellation noise to exactly zero. Near-zero gains from
            // fsum() on near-equal convective/radiative values can fall either side
            // of zero across platforms, producing platform-specific heat balance
            // output. 1e-6 W is ~7 orders of magnitude below any meaningful
            // per-timestep gain.
            let gains_heat_cool = if relative_eq!(gains_heat_cool, 0.0, epsilon = 1e-6) {
                0.0
            } else {
                gains_heat_cool
            };

            let frac_convective =
                if !relative_eq!(gains_heat_cool, 0.0, epsilon = 1e-10, max_relative = 1e-9) {
                    hc_output_convective_total
                        / (hc_output_convective_total + hc_output_radiative_total)
                } else {
                    1.0
                };

            // Calculate final temperatures achieved
            heat_balance_map.insert(
                z_name.into(),
                zone.update_temperatures(
                    delta_t,
                    temp_ext_air,
                    gains_internal_zone[z_name],
                    gains_solar_zone[z_name],
                    gains_heat_cool,
                    frac_convective,
                    ach_cooling,
                    avg_air_supply_temp,
                    simtime,
                )?,
            );
            internal_air_temp.insert(z_name.into(), zone.temp_internal_air());
            operative_temp.insert(z_name.into(), zone.temp_operative());

            for h_name in h_name_list_sorted_zone[z_name].iter() {
                *space_heat_provided_system
                    .entry(h_name.into())
                    .or_insert(0.0) += space_heat_provided_zone_system[h_name];
            }
            for c_name in c_name_list_sorted_zone[z_name].iter() {
                *space_cool_provided_system
                    .entry(c_name.into())
                    .or_insert(0.0) += space_cool_provided_zone_system[c_name];
            }
        }

        Ok(SpaceHeatingCalculation {
            gains_internal_zone,
            gains_solar_zone,
            operative_temp,
            internal_air_temp,
            space_heat_demand_zone,
            space_cool_demand_zone,
            space_heat_demand_unmet_zone,
            space_cool_demand_unmet_zone,
            space_heat_provided_system,
            space_cool_provided_system,
            internal_gains_ductwork,
            heat_balance_map,
        })
    }

    /// Determine highest-priority system that is in its required heating
    /// or cooling period (and not just the setback period)
    ///
    /// Arguments:
    /// * `hc_name_list_sorted` - list of heating or cooling systems (not combined
    ///                                list), sorted in order of priority
    /// * `space_heat_cool_systems` - dict of space heating or cooling system objects
    ///                                   (not combined list)
    fn highest_priority_required_system(
        &self,
        hc_name_list_sorted: &[ArcStr],
        space_heat_cool_systems: SpaceHeatCoolSystems,
        simtime: Timestep,
    ) -> anyhow::Result<Option<ArcStr>> {
        let mut hc_name_highest_req = Default::default();
        for hc_name in hc_name_list_sorted {
            if !hc_name.is_empty()
                && space_heat_cool_systems
                    .in_required_period_for_name(hc_name, simtime)
                    .unwrap_or(false)
            {
                hc_name_highest_req = Some(hc_name.clone());
                break;
            }
        }

        Ok(hc_name_highest_req)
    }

    /// Calculate how much space heating / cooling demand is unmet.
    ///
    /// The unmet demand is the heating/cooling still required to reach
    /// setpoint after the actual output of all heating and cooling systems
    /// has been applied to the zone. It is obtained by recomputing the zone
    /// demand (BS EN ISO 52016-1) with the combined convective and radiative
    /// output of every system fed back in as gains, rather than by subtracting
    /// that output from the originally calculated demand. This accounts for
    /// output delivered at the differing convective/radiative splits of the
    /// active systems, and means a heating system absorbing heat from a warm
    /// zone (negative output) contributes to cooling - and a cooling system
    /// releasing heat to a cool zone contributes to heating - instead of being
    /// misreported as unmet demand.
    ///
    /// Demand is only considered unmet within the required heating/cooling
    /// period, which excludes times when a system is on only due to setback or
    /// advanced start. The recomputed demand uses the convective fraction of
    /// the highest-priority system that is in its required period, and the
    /// setpoint its schedule requires, without any change advanced start makes
    /// ahead of it; where systems have different required periods,
    /// lower-priority systems in their required period are ignored in favour of
    /// that highest-priority one.
    fn unmet_demand(
        &self,
        delta_t_h: f64,
        temp_ext_air: f64,
        z_name: &str,
        zone: &Zone,
        gains_internal: f64,
        gains_solar: f64,
        frac_convective_heat_system: &IndexMap<ArcStr, f64>,
        frac_convective_cool_system: &IndexMap<ArcStr, f64>,
        h_name_list_sorted: &[ArcStr],
        c_name_list_sorted: &[ArcStr],
        hc_output_convective: &IndexMap<ArcStr, f64>,
        hc_output_radiative: &IndexMap<ArcStr, f64>,
        ach_max: f64,
        ach_target: f64,
        avg_air_supply_temp: f64,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64)> {
        // Determine highest-priority system that is in its required heating
        // or cooling period (and not just the setback period)
        let h_name_highest_req = self.highest_priority_required_system(
            h_name_list_sorted,
            SpaceHeatCoolSystems::Heat(&self.space_heat_systems),
            timestep,
        )?;
        let c_name_highest_req = self.highest_priority_required_system(
            c_name_list_sorted,
            SpaceHeatCoolSystems::Cool(&self.space_cool_systems),
            timestep,
        )?;

        // If no heating or cooling system is in its required period, no demand
        // can be unmet
        if h_name_highest_req.is_none() && c_name_highest_req.is_none() {
            return Ok((0.0, 0.0));
        }

        // Use the required setpoint and convective fraction of the
        // highest-priority system that is in its required period. Where there
        // is no such system on the heating (or cooling) side, use a setpoint
        // that produces no demand on that side, so its convective fraction is
        // immaterial.
        let (frac_convective_heat, temp_setpnt_heat) =
            if let Some(h_name_highest_req) = &h_name_highest_req {
                (
                    frac_convective_heat_system[h_name_highest_req],
                    self.control_setpoint_system[h_name_highest_req].setpnt_required(timestep),
                )
            } else {
                (1.0, TEMP_SETPNT_HEAT_NONE.into())
            };
        let (frac_convective_cool, temp_setpnt_cool) =
            if let Some(c_name_highest_req) = &c_name_highest_req {
                (
                    frac_convective_cool_system[c_name_highest_req],
                    self.control_setpoint_system[c_name_highest_req].setpnt_required(timestep),
                )
            } else {
                (1.0, TEMP_SETPNT_COOL_NONE.into())
            };

        // Combined convective and radiative output of all heating and cooling
        // systems, fed back in as gains so the recomputed demand is the residual
        // still required to reach setpoint
        let (gains_heat_cool_convective, gains_heat_cool_radiative) =
            self.gains_heat_cool(delta_t_h, hc_output_convective, hc_output_radiative);

        let (unmet_demand_heat, unmet_demand_cool, _, _) = zone.space_heat_cool_demand(
            delta_t_h,
            temp_ext_air,
            gains_internal,
            gains_solar,
            frac_convective_heat,
            frac_convective_cool,
            temp_setpnt_heat.ok_or_else(|| {
                anyhow!(
                    "Control did not have heating setpoint available in timestep {}",
                    timestep.index
                )
            })?,
            temp_setpnt_cool.ok_or_else(|| {
                anyhow!(
                    "Control did not have cooling setpoint available in timestep {}",
                    timestep.index
                )
            })?,
            avg_air_supply_temp,
            gains_heat_cool_convective.into(),
            gains_heat_cool_radiative.into(),
            AirChangesPerHourArgument::from_ach_target_windows_open(ach_target, ach_max),
            timestep,
        )?;

        // space_heat_cool_demand returns cooling demand as a negative value, so
        // negating it gives the unmet cooling magnitude. Only one of the two is
        // ever non-zero for a given timestep, so their sum is the combined
        // figure reported against the zone.
        let unmet_demand_cool_mag = -unmet_demand_cool;
        let unmet_demand = unmet_demand_heat + unmet_demand_cool_mag;

        if unmet_demand > 0.0 {
            self.energy_supply_conn_unmet_demand_zone[z_name]
                .demand_energy(unmet_demand, timestep.index)?;
        }

        Ok((unmet_demand_heat, unmet_demand_cool_mag))
    }

    pub fn run(&self) -> anyhow::Result<Output> {
        let simulation_time = self.simulation_time.as_ref().to_owned();
        let vec_capacity = || Vec::with_capacity(simulation_time.total_steps());

        let mut timestep_array = vec_capacity();
        let mut gains_internal_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut gains_solar_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut operative_temp_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut internal_air_temp_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut space_heat_demand_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut space_cool_demand_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut space_heat_demand_unmet_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut space_cool_demand_unmet_dict: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut space_heat_provided_dict: IndexMap<Option<ArcStr>, Vec<f64>> = Default::default();
        let mut space_cool_provided_dict: IndexMap<Option<ArcStr>, Vec<f64>> = Default::default();
        let mut zone_list: Vec<ArcStr> = Default::default();
        let mut heat_balance_all_dict: HeatBalanceAllResults = IndexMap::from([
            (HeatBalanceNodeType::AirNode, Default::default()),
            (HeatBalanceNodeType::InternalBoundary, Default::default()),
            (HeatBalanceNodeType::ExternalBoundary, Default::default()),
        ]);
        let mut heat_source_wet_results_dict: IndexMap<ArcStr, ResultsPerTimestep> =
            Default::default();
        let mut heat_source_wet_results_annual_dict: IndexMap<ArcStr, ResultsAnnual> =
            Default::default();
        let mut emitters_output_dict: IndexMap<ArcStr, Vec<Option<OutputEmitters>>> =
            Default::default();
        let mut esh_output_dict: IndexMap<ArcStr, Vec<StorageHeaterDetailedResult>> =
            Default::default();
        let mut vent_output_list: Vec<VentilationDetailedResult> = Default::default();
        let mut hot_water_source_results: IndexMap<ArcStr, Vec<Vec<StringOrNumber>>> =
            Default::default();

        for z_name in self.zones.keys() {
            gains_internal_dict.insert(z_name.clone(), vec_capacity());
            gains_solar_dict.insert(z_name.clone(), vec_capacity());
            operative_temp_dict.insert(z_name.clone(), vec_capacity());
            internal_air_temp_dict.insert(z_name.clone(), vec_capacity());
            space_heat_demand_dict.insert(z_name.clone(), vec_capacity());
            space_cool_demand_dict.insert(z_name.clone(), vec_capacity());
            space_heat_demand_unmet_dict.insert(z_name.clone(), vec_capacity());
            space_cool_demand_unmet_dict.insert(z_name.clone(), vec_capacity());
            zone_list.push(z_name.clone());
            for (node_type, heat_balance_value) in heat_balance_all_dict.iter_mut() {
                heat_balance_value.insert(
                    z_name.clone(),
                    HeatBalanceAggregate::with_capacity(simulation_time.total_steps(), *node_type),
                );
            }
        }

        for z_h_names in self.heat_system_name_for_zone.values() {
            for h_name in z_h_names {
                let h_name = match h_name.as_ref() {
                    "" => None,
                    _ => Some(h_name.clone()),
                };
                space_heat_provided_dict.insert(h_name, vec_capacity());
            }
        }

        for z_c_names in self.cool_system_name_for_zone.values() {
            for c_name in z_c_names {
                let c_name = match c_name.as_ref() {
                    "" => None,
                    _ => Some(c_name.clone()),
                };
                space_cool_provided_dict.insert(c_name, vec_capacity());
            }
        }

        let mut list_hot_water_source_names_incl_electric_showers: Vec<ArcStr> = self
            .hot_water_sources
            .keys()
            .map(|x| x.to_string().into())
            .collect();
        list_hot_water_source_names_incl_electric_showers
            .push(ELECTRIC_SHOWERS_HWS_NAME.to_string().into());

        let mut hot_water_demand: IndexMap<ArcStr, Vec<f64>> =
            list_hot_water_source_names_incl_electric_showers
                .iter()
                .map(|hws_name| (hws_name.clone(), vec_capacity()))
                .collect();
        let mut hot_water_energy_demand_at_tapping_points: IndexMap<ArcStr, Vec<f64>> =
            list_hot_water_source_names_incl_electric_showers
                .iter()
                .map(|hws_name| (hws_name.clone(), vec_capacity()))
                .collect();
        let mut hot_water_energy_demand_at_hot_water_source: IndexMap<ArcStr, Vec<f64>> = self
            .hot_water_sources
            .keys()
            .map(|hws_name| (hws_name.clone(), vec_capacity()))
            .collect();
        let mut hot_water_energy_output: IndexMap<ArcStr, Vec<f64>> = self
            .hot_water_sources
            .keys()
            .map(|hws_name| (hws_name.clone(), vec_capacity()))
            .collect();
        let mut hot_water_duration: IndexMap<ArcStr, Vec<f64>> =
            list_hot_water_source_names_incl_electric_showers
                .iter()
                .map(|hws_name| (hws_name.clone(), vec_capacity()))
                .collect();
        let mut hot_water_no_events: IndexMap<ArcStr, Vec<f64>> =
            list_hot_water_source_names_incl_electric_showers
                .iter()
                .map(|hws_name| (hws_name.clone(), vec_capacity()))
                .collect();
        let mut hot_water_pipework: IndexMap<ArcStr, Vec<f64>> =
            list_hot_water_source_names_incl_electric_showers
                .iter()
                .map(|hws_name| (hws_name.clone(), vec_capacity()))
                .collect();
        let mut hot_water_primary_pipework: IndexMap<ArcStr, Vec<f64>> = self
            .hot_water_sources
            .keys()
            .map(|hws_name| (hws_name.clone(), vec_capacity()))
            .collect();
        let mut hot_water_storage_losses: IndexMap<ArcStr, Vec<f64>> = self
            .hot_water_sources
            .keys()
            .map(|hws_name| (hws_name.clone(), vec_capacity()))
            .collect();
        let mut ductwork_gains_list = vec_capacity();
        self.initial_loop.store(true, Ordering::SeqCst);
        let mut internal_pressure_window: IndexMap<ReportingFlag, f64> = Default::default();

        let delta_t_h = simulation_time.step_in_hours();

        // Loop over each timestep
        #[cfg(feature = "indicatif")]
        let simulation_time_iter = {
            let pb = ProgressBar::new(simulation_time.total_steps() as u64);
            pb.set_style(ProgressStyle::with_template("{spinner:.cyan} [{elapsed_precise}] [{bar:80.green/red}] ({human_pos}/{human_len}, ETA {eta})").expect("Could not create progress bar style"));
            simulation_time.progress_with(pb)
        };
        #[cfg(not(feature = "indicatif"))]
        let simulation_time_iter = simulation_time;

        for t_it in simulation_time_iter {
            timestep_array.push(t_it.time);
            self.update_temp_internal_air();

            let WaterHeatingCalculation {
                hw_demand_vol,
                hw_duration,
                no_events,
                hw_energy_demand_at_tapping_points,
                hw_energy_demand_at_hot_water_source,
                hw_energy_output,
                pw_losses_total,
                primary_pw_losses,
                storage_losses,
                gains_internal_dhw,
            } = self.domestic_hot_water_demand.calc_water_heating(
                t_it,
                self.temp_internal_air_prev_timestep(),
                self.external_conditions.air_temp(t_it),
            )?;

            let mut gains_internal_dhw_on_site_generation = gains_internal_dhw
                .into_values()
                .sum_with_accumulator::<Sum2<_>>();

            let mut gains_internal_hb = 0.;
            // Adding heat battery losses to internal gains
            for heat_source_wet in self.heat_sources_wet.values() {
                if let WetHeatSource::HeatBattery(battery) = heat_source_wet {
                    gains_internal_hb +=
                        battery.get_battery_losses() * WATTS_PER_KILOWATT as f64 / t_it.step
                }
            }

            // loop through on-site energy generation
            for pv in self.on_site_generation.values() {
                // Get energy produced for the current timestep
                let (_energy_produced, energy_lost) = pv.produce_energy(t_it)?;
                // Add the energy lost figure to the internal gains if it is considered inside the building
                if pv.inverter_is_inside() {
                    gains_internal_dhw_on_site_generation +=
                        energy_lost * WATTS_PER_KILOWATT as f64 / t_it.step;
                }
            }

            let SpaceHeatingCalculation {
                gains_internal_zone,
                gains_solar_zone,
                operative_temp,
                internal_air_temp,
                space_heat_demand_zone,
                space_cool_demand_zone,
                space_heat_demand_unmet_zone,
                space_cool_demand_unmet_zone,
                space_heat_provided_system: space_heat_provided,
                space_cool_provided_system: space_cool_provided,
                internal_gains_ductwork: ductwork_gains,
                heat_balance_map: heat_balance_dict,
            } = self.calc_space_heating(
                delta_t_h,
                gains_internal_dhw_on_site_generation,
                gains_internal_hb,
                &mut internal_pressure_window,
                t_it,
            )?;

            // if there were any obscure errors here reported via the reporter, report them up
            if let Some(error) = self.obscure_error_reporter.found_error() {
                return Err(anyhow!(error));
            }

            // Perform calculations that can only be done after all heating
            // services have been calculated
            for system in self.timestep_end_calcs.read().iter() {
                system.timestep_end(t_it)?;
            }

            for (z_name, gains_internal) in gains_internal_zone {
                gains_internal_dict
                    .get_mut(&z_name)
                    .unwrap()
                    .push(gains_internal);
            }

            for (z_name, gains_solar) in gains_solar_zone {
                gains_solar_dict.get_mut(&z_name).unwrap().push(gains_solar);
            }

            for (z_name, temp) in operative_temp {
                operative_temp_dict.get_mut(&z_name).unwrap().push(temp);
            }

            for (z_name, temp) in internal_air_temp {
                internal_air_temp_dict.get_mut(&z_name).unwrap().push(temp);
            }

            for (z_name, demand) in space_heat_demand_zone {
                space_heat_demand_dict
                    .get_mut(&z_name)
                    .unwrap()
                    .push(demand);
            }

            for (z_name, demand) in space_cool_demand_zone {
                space_cool_demand_dict
                    .get_mut(&z_name)
                    .unwrap()
                    .push(demand);
            }

            for (z_name, demand) in space_heat_demand_unmet_zone {
                space_heat_demand_unmet_dict
                    .get_mut(&z_name)
                    .unwrap()
                    .push(demand);
            }

            for (z_name, demand) in space_cool_demand_unmet_zone {
                space_cool_demand_unmet_dict
                    .get_mut(&z_name)
                    .unwrap()
                    .push(demand);
            }

            for (h_name, output) in space_heat_provided {
                let h_name = match h_name.as_ref() {
                    "" => None,
                    _ => Some(h_name.clone()),
                };
                space_heat_provided_dict
                    .get_mut(&h_name)
                    .unwrap()
                    .push(output);
            }

            for (c_name, output) in space_cool_provided {
                let c_name = match c_name.as_ref() {
                    "" => None,
                    _ => Some(c_name.clone()),
                };
                space_cool_provided_dict
                    .get_mut(&c_name)
                    .unwrap()
                    .push(output);
            }

            for (z_name, hb_dict) in heat_balance_dict {
                if let Some(hb_dict) = hb_dict {
                    let HeatBalance {
                        air_node,
                        internal_boundary,
                        external_boundary,
                    } = hb_dict;
                    let air_node_aggregate = heat_balance_all_dict
                        .get_mut(&HeatBalanceNodeType::AirNode)
                        .unwrap()
                        .get_mut(&z_name)
                        .unwrap();
                    air_node_aggregate.push_air_node(air_node);
                    let internal_boundary_aggregate = heat_balance_all_dict
                        .get_mut(&HeatBalanceNodeType::InternalBoundary)
                        .unwrap()
                        .get_mut(&z_name)
                        .unwrap();
                    internal_boundary_aggregate.push_internal_boundary(internal_boundary);
                    let external_boundary_aggregate = heat_balance_all_dict
                        .get_mut(&HeatBalanceNodeType::ExternalBoundary)
                        .unwrap()
                        .get_mut(&z_name)
                        .unwrap();
                    external_boundary_aggregate.push_external_boundary(external_boundary);
                }
            }

            fn append_dict_vals_to_dict_lists(
                destination: &mut IndexMap<ArcStr, Vec<f64>>,
                origin: &IndexMap<ArcStr, f64>,
            ) {
                for (key, value) in origin {
                    destination[key].push(*value);
                }
            }

            append_dict_vals_to_dict_lists(&mut hot_water_demand, &hw_demand_vol);
            append_dict_vals_to_dict_lists(
                &mut hot_water_energy_demand_at_tapping_points,
                &hw_energy_demand_at_tapping_points,
            );
            append_dict_vals_to_dict_lists(
                &mut hot_water_energy_demand_at_hot_water_source,
                &hw_energy_demand_at_hot_water_source,
            );
            append_dict_vals_to_dict_lists(&mut hot_water_energy_output, &hw_energy_output);
            append_dict_vals_to_dict_lists(&mut hot_water_duration, &hw_duration);
            let no_events = no_events
                .iter()
                .map(|(k, v)| (k.clone(), *v as f64))
                .collect();
            append_dict_vals_to_dict_lists(&mut hot_water_no_events, &no_events);
            append_dict_vals_to_dict_lists(&mut hot_water_pipework, &pw_losses_total);
            append_dict_vals_to_dict_lists(&mut hot_water_primary_pipework, &primary_pw_losses);
            append_dict_vals_to_dict_lists(&mut hot_water_storage_losses, &storage_losses);

            ductwork_gains_list.push(ductwork_gains);

            for supply in self.energy_supplies.values() {
                let supply = supply.read();
                supply.calc_energy_import_export_betafactor(t_it)?;
                supply.calc_energy_import_from_grid_to_battery(t_it)?;
                supply.calc_energy_export_from_battery_to_grid(t_it)?;
                supply.timestep_end()?;
            }

            for diverter in &self.diverters {
                diverter.write().timestep_end();
            }

            for (_, control) in &self.smart_appliance_controls {
                control.update_demand_buffer(t_it)?;
            }
        }

        // Report detailed outputs from heat source wet objects, if requested and available
        // to take same type (IndexMap<ArcStr, Vec<ResultParamValue> or IndexMap<ArcStr, Vec<f64>)
        let hot_water_energy_output_as_result_param_value: IndexMap<ArcStr, Vec<ResultParamValue>> =
            hot_water_energy_output
                .iter()
                .map(|(key, value)| {
                    (
                        key.clone(),
                        value
                            .iter()
                            .map(|element: &f64| element.into())
                            .collect_vec(),
                    )
                })
                .collect();
        if self.detailed_output_heating_cooling {
            for (name, heat_source_wet) in self.heat_sources_wet.iter() {
                let name: ArcStr = name.as_str().into();
                if let Some((results, results_annual)) = heat_source_wet.output_detailed_results(
                    &hot_water_energy_output_as_result_param_value,
                    &self.hotwatersource_name_for_heatsourcewet_service,
                ) {
                    heat_source_wet_results_dict.insert(name.clone(), results);
                    heat_source_wet_results_annual_dict.insert(name.clone(), results_annual);
                }
            }

            // Emitter detailed output results are stored with respect to heat_system_name
            for (heat_system_name, heat_system) in self.space_heat_systems.iter() {
                if let Some(emitters_output) = heat_system.lock().output_emitter_results() {
                    emitters_output_dict.insert(heat_system_name.to_owned(), emitters_output);
                }
            }

            // ESH detailed output results are stored with respect to heat_system_name
            for (heat_system_name, heat_system) in self.space_heat_systems.iter() {
                if let Some(esh_output) = heat_system.lock().output_esh_results() {
                    esh_output_dict.insert(heat_system_name.to_owned(), esh_output);
                }
            }

            vent_output_list = self.ventilation.output_vent_results().read().clone();

            // Detailed output results collected from storage tank class function
            for (name, hot_water_source) in self.hot_water_sources.iter() {
                if let HotWaterSource::PreHeated(source) = hot_water_source {
                    match source {
                        HotWaterStorageTank::StorageTank(storage_tank) => {
                            if let Some(hot_water_source_output) =
                                storage_tank.read().output_results()
                            {
                                hot_water_source_results
                                    .insert(name.to_string().into(), hot_water_source_output);
                            }
                        }
                        HotWaterStorageTank::SmartHotWaterTank(smart_storage_tank) => {
                            if let Some(hot_water_source_output) =
                                smart_storage_tank.read().output_results()
                            {
                                hot_water_source_results
                                    .insert(name.to_string().into(), hot_water_source_output);
                            }
                        }
                        #[cfg(test)]
                        HotWaterStorageTank::Mock(_source) => {}
                    }
                }
            }
        }

        // Return results from all energy supplies
        let mut results_totals: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut results_end_user: IndexMap<ArcStr, IndexMap<ArcStr, Vec<f64>>> = Default::default();
        let mut energy_import: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut energy_export: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut grid_to_consumption: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut generation_to_grid: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut energy_export_from_generation: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut energy_generated_consumed: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut energy_to_storage: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut energy_from_storage: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut storage_from_grid: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut storage_to_grid: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut battery_state_of_charge: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut energy_diverted: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut generation_curtailed: IndexMap<ArcStr, Vec<f64>> = Default::default();
        let mut beta_factor: IndexMap<ArcStr, Vec<f64>> = Default::default();
        for (name, supply) in self
            .energy_supplies
            .iter()
            .map(|(name, supply)| (name.to_owned(), Arc::clone(supply)))
        {
            let name: ArcStr = name.to_string().into();
            let supply = supply.read();
            results_totals.insert(name.clone(), supply.results_total());
            results_end_user.insert(name.clone(), supply.results_by_end_user());
            energy_import.insert(name.clone(), supply.get_energy_import());
            energy_export.insert(name.clone(), supply.get_energy_export());
            grid_to_consumption.insert(name.clone(), supply.get_grid_to_consumption());
            generation_to_grid.insert(name.clone(), supply.get_energy_export_from_generation());
            energy_export_from_generation
                .insert(name.clone(), supply.get_energy_export_from_generation());
            energy_generated_consumed.insert(name.clone(), supply.get_energy_generated_consumed());
            let (energy_to, energy_from, storage_from, storage_to, state_of_charge) =
                supply.get_battery_energy_flows();
            energy_to_storage.insert(name.clone(), energy_to);
            energy_from_storage.insert(name.clone(), energy_from);
            storage_from_grid.insert(name.clone(), storage_from);
            storage_to_grid.insert(name.clone(), storage_to);
            battery_state_of_charge.insert(name.clone(), state_of_charge);
            energy_diverted.insert(name.clone(), supply.get_energy_diverted());
            generation_curtailed.insert(name.clone(), supply.get_energy_generation_curtailed());
            beta_factor.insert(name, supply.get_beta_factor());
        }

        // Heat batteries record charging and auxiliary energy on their own connection rather than
        // the per-service connections, so it must be apportioned into each service's CoP denominator.
        let (hot_water_charging_input, space_heat_charging_input) =
            self.charging_energy_for_indirect_sources(&results_end_user);

        let dhw_cop_dict = self.heat_cool_cop(
            &hot_water_energy_output
                .into_iter()
                .map(|(k, v)| (Some(k.clone()), v))
                .collect(),
            &results_end_user,
            self.energy_supply_conn_names_for_hot_water_source
                .iter()
                .map(|(k, v)| {
                    (
                        k.to_string().into(),
                        v.iter().map(|x| x.as_str().into()).collect(),
                    )
                })
                .collect(),
            Some(&hot_water_charging_input),
        );
        let heat_cop_dict = self.heat_cool_cop(
            &space_heat_provided_dict,
            &results_end_user,
            self.energy_supply_conn_names_for_space_heat_systems
                .iter()
                .map(|(k, v)| (k.clone(), vec![v.clone()]))
                .collect(),
            Some(&space_heat_charging_input),
        );
        let cool_cop_dict = self.heat_cool_cop(
            &space_cool_provided_dict,
            &results_end_user,
            self.space_cool_systems
                .keys()
                .map(|system_name| (system_name.clone(), vec![system_name.clone()]))
                .collect(),
            None,
        );

        // Calculated per zone and separately for heating and cooling. Summing unmet demand
        // across zones, or heating and cooling together, before taking the rises would let
        // one zone's recovery, or a switch between heating and cooling, cancel a rise
        // elsewhere that is a shortfall in its own right.
        // Hot water unmet demand is not included. It is recorded per event, the whole event
        // at a time, so consecutive values are separate failed events rather than a
        // persisting deficit, and there is no repetition to remove.

        let space_heat_demand_unmet_incremental_dict: IndexMap<ArcStr, Vec<f64>> =
            space_heat_demand_unmet_dict
                .iter()
                .map(|(z_name, demand_unmet)| {
                    (z_name.clone(), demand_unmet_incremental(demand_unmet))
                })
                .collect();
        let space_cool_demand_unmet_incremental_dict: IndexMap<ArcStr, Vec<f64>> =
            space_cool_demand_unmet_dict
                .iter()
                .map(|(z_name, demand_unmet)| {
                    (z_name.clone(), demand_unmet_incremental(demand_unmet))
                })
                .collect();

        let output_zone_data = OutputZoneData {
            internal_gains: gains_internal_dict,
            solar_gains: gains_solar_dict,
            operative_temp: operative_temp_dict,
            internal_air_temp: internal_air_temp_dict,
            space_heat_demand: space_heat_demand_dict,
            space_cool_demand: space_cool_demand_dict,
            space_heat_demand_unmet: space_heat_demand_unmet_dict,
            space_cool_demand_unmet: space_cool_demand_unmet_dict,
            space_heat_demand_unmet_incremental: space_heat_demand_unmet_incremental_dict,
            space_cool_demand_unmet_incremental: space_cool_demand_unmet_incremental_dict,
        };

        let output_core = OutputCore {
            timestep_array,
            results_totals,
            results_end_user,
            energy_import,
            energy_export,
            grid_to_consumption,
            generation_to_grid,
            energy_generated_consumed,
            energy_to_storage,
            energy_from_storage,
            storage_from_grid,
            storage_to_grid,
            battery_state_of_charge,
            energy_diverted,
            generation_curtailed,
            beta_factor,
            zone_data: output_zone_data,
            zone_list,
            heating_cooling_system: OutputHeatingCoolingSystem {
                heating_system_output: space_heat_provided_dict,
                cooling_system_output: space_cool_provided_dict,
            },
            hot_water_systems: OutputHotWaterSystems {
                demand: hot_water_demand,
                energy_demand_at_hot_water_source: hot_water_energy_demand_at_hot_water_source,
                energy_demand_at_tapping_points: hot_water_energy_demand_at_tapping_points,
                duration: hot_water_duration,
                events_count: hot_water_no_events,
                losses_pipework: hot_water_pipework,
                losses_primary_pipework: hot_water_primary_pipework,
                losses_storage: hot_water_storage_losses,
            },
            cop: OutputCop {
                space_heating_system: heat_cop_dict,
                space_cooling_system: cool_cop_dict,
                hot_water_system: dhw_cop_dict,
            },
            ductwork_gains: ductwork_gains_list,
            heat_balance_all: heat_balance_all_dict
                .into_iter()
                .map(|(k, v)| {
                    (
                        k.into(),
                        v.into_iter()
                            .map(|(k, v)| (k, v.into_index_map()))
                            .collect(),
                    )
                })
                .collect(), // TODO (from Python) could be output object too fixed keys...
            heat_source_wet_results: heat_source_wet_results_dict,
            heat_source_wet_results_annual: heat_source_wet_results_annual_dict,
            hot_water_source_results,
            emitters: emitters_output_dict
                .into_iter()
                .map(|(k, v)| {
                    (
                        k,
                        v.into_iter()
                            .enumerate()
                            .filter_map(|(k, v)| v.map(|v| (k, v)))
                            .collect(),
                    )
                })
                .collect(),
            electric_storage_heaters: esh_output_dict
                .into_iter()
                .map(|(k, v)| {
                    (
                        k,
                        v.into_iter()
                            .enumerate()
                            .map(|(k, v)| (k, v.into()))
                            .collect(),
                    )
                })
                .collect(),
            ventilation: vent_output_list.into_iter().map(Into::into).collect(),
        };

        Ok(Output {
            static_: self.calculate_output_static()?,
            summary: self.calculate_output_summary(&output_core),
            core: output_core,
            metadata: OutputMetadata {
                hem_core_version: HEM_VERSION.into(),
            },
        })
    }

    /// Sum energy consumption over the calculation period for the given connection names.
    fn energy_consumed_for_conn_names(
        results_end_user: &IndexMap<ArcStr, IndexMap<ArcStr, Vec<f64>>>,
        energy_supply_conn_names: &[ArcStr],
    ) -> f64 {
        results_end_user
            .iter()
            .filter(|(fuel_name, _)| {
                ![
                    UNMET_DEMAND_SUPPLY_NAME,
                    ENERGY_FROM_ENVIRONMENT_SUPPLY_NAME,
                ]
                .contains(&(*fuel_name).clone().as_str())
            })
            .map(|(_, fuel_summary)| {
                fuel_summary
                    .iter()
                    .filter_map(|(conn_name, energy_cons)| {
                        energy_supply_conn_names
                            .contains(conn_name)
                            .then_some(precise_sum(energy_cons))
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    /// Sum the energy a heat battery delivers to the given per-service connections
    fn energy_delivered_by_heat_battery(
        &self,
        battery_name: &ArcStr,
        energy_supply_conn_names: &[ArcStr],
    ) -> f64 {
        let delivered_by_service =
            self.heat_sources_wet[battery_name].battery_energy_delivered_by_service();

        energy_supply_conn_names
            .iter()
            .map(|conn_name| {
                delivered_by_service
                    .as_ref()
                    .map(|delivered_by_service| {
                        delivered_by_service
                            .get(conn_name)
                            .copied()
                            .unwrap_or_default()
                    })
                    .unwrap_or_default()
            })
            .sum_with_accumulator::<Sum2<_>>()
    }

    /// Apportion each heat battery's charging energy across the services it supplies.
    ///
    /// A heat battery records its charging and standby/pump energy on a single connection named
    /// after the battery, rather than on the per-service connections that build the CoP
    /// denominators. That energy must therefore be added back into the denominator of every
    /// service the battery feeds, otherwise the CoP is physically impossible (the input only
    /// reflects the near-zero per-service connection). Where a battery serves both hot water and
    /// space heating, its charging energy is split between the services in proportion to the
    /// energy the battery delivers to each over the calculation period, as recorded by the
    /// battery itself.
    fn charging_energy_for_indirect_sources(
        &self,
        results_end_user: &IndexMap<ArcStr, IndexMap<ArcStr, Vec<f64>>>,
    ) -> (IndexMap<ArcStr, f64>, IndexMap<ArcStr, f64>) {
        // Arc<RwLock<_>> because we need to pass them as mutable references
        let hot_water_additional_input: Arc<RwLock<IndexMap<ArcStr, f64>>> = Default::default();
        let space_heating_additional_input: Arc<RwLock<IndexMap<ArcStr, f64>>> = Default::default();

        // Group the services supplied by each battery so its charging energy can be split across
        // the hot water and space heating sides together. Each service carries the energy the
        // battery delivers to it (the proportioning weight) and the accumulator it contributes to,
        // so no per-service type discrimination is needed.
        #[allow(clippy::type_complexity)]
        let mut services_for_battery: IndexMap<
            ArcStr,
            Vec<(f64, Arc<RwLock<IndexMap<ArcStr, f64>>>, ArcStr)>,
        > = Default::default();
        for (hw_name, battery_names) in self.heat_battery_names_for_hot_water_source.iter() {
            let conn_names = &self.energy_supply_conn_names_for_hot_water_source[hw_name];
            for battery_name in battery_names {
                let delivered = self.energy_delivered_by_heat_battery(battery_name, conn_names);
                services_for_battery
                    .entry(battery_name.clone())
                    .or_default()
                    .push((
                        delivered,
                        hot_water_additional_input.clone(),
                        hw_name.clone(),
                    ));
            }
        }
        for (sh_name, battery_names) in self.heat_battery_names_for_space_heat_systems.iter() {
            let conn_names =
                &[self.energy_supply_conn_names_for_space_heat_systems[sh_name].clone()];
            for battery_name in battery_names {
                let delivered = self.energy_delivered_by_heat_battery(battery_name, conn_names);
                services_for_battery
                    .entry(battery_name.clone())
                    .or_default()
                    .push((
                        delivered,
                        space_heating_additional_input.clone(),
                        sh_name.clone(),
                    ));
            }
        }

        for (battery_name, services) in services_for_battery {
            let charging_energy = Self::energy_consumed_for_conn_names(
                results_end_user,
                &self.charging_connection_names_for_heat_battery[&battery_name],
            );
            let delivered_total = services
                .iter()
                .map(|(delivered, _, _)| *delivered)
                .sum_with_accumulator::<Sum2<_>>();
            let service_count = services.len();
            for (delivered, accumulator, service_name) in services {
                let share = if relative_eq!(delivered_total, 0.0, epsilon = 1e-10) {
                    // The battery delivered no energy to any service over the whole calculation
                    // period; split evenly so the charging energy still appears in each
                    // (zero-output) CoP denominator.
                    1.0 / service_count as f64
                } else {
                    delivered / delivered_total
                };
                {
                    let mut accumulator = accumulator.write();
                    let prev_service_value =
                        accumulator.get(&service_name).copied().unwrap_or_default();
                    accumulator.insert(
                        service_name.clone(),
                        prev_service_value + share * charging_energy,
                    );
                }
            }
        }

        (
            Arc::try_unwrap(hot_water_additional_input)
                .unwrap()
                .into_inner(),
            Arc::try_unwrap(space_heating_additional_input)
                .unwrap()
                .into_inner(),
        )
    }

    /// Calculate overall CoP over calculation period for each heating and cooling system
    fn heat_cool_cop(
        &self,
        energy_provided: &IndexMap<Option<ArcStr>, Vec<f64>>,
        results_end_user: &IndexMap<ArcStr, IndexMap<ArcStr, Vec<f64>>>,
        energy_supply_conn_name_for_space_hc_system: IndexMap<ArcStr, Vec<ArcStr>>,
        additional_input_per_system: Option<&IndexMap<ArcStr, f64>>,
    ) -> IndexMap<ArcStr, NumberOrDivisionByZero> {
        let mut hc_output_overall: IndexMap<ArcStr, f64> = Default::default();
        let mut hc_input_overall: IndexMap<ArcStr, f64> = Default::default();
        let mut cop_dict: IndexMap<ArcStr, NumberOrDivisionByZero> = Default::default();
        // TODO review hc_name type, we're using "" instead of None
        for (hc_name, hc_output) in energy_provided {
            let hc_name = match hc_name.as_ref() {
                Some(hc_name) if !hc_name.is_empty() => hc_name,
                _ => continue,
            };
            hc_output_overall.insert(hc_name.clone(), precise_sum(hc_output).abs());
            hc_input_overall.insert(
                hc_name.clone(),
                Self::energy_consumed_for_conn_names(
                    results_end_user,
                    &energy_supply_conn_name_for_space_hc_system[hc_name],
                ),
            );
            if let Some(additional_input_per_system) = additional_input_per_system {
                hc_input_overall[hc_name] += additional_input_per_system
                    .get(hc_name)
                    .copied()
                    .unwrap_or_default();
            }

            cop_dict.insert(
                hc_name.clone(),
                if hc_input_overall[hc_name] > 0. {
                    NumberOrDivisionByZero::Number(
                        hc_output_overall[hc_name] / hc_input_overall[hc_name],
                    )
                } else {
                    NumberOrDivisionByZero::DivisionByZero
                },
            );
        }

        cop_dict
    }

    fn calculate_output_static(&self) -> anyhow::Result<OutputStatic> {
        let HtcHlpCalculation {
            total_htc: heat_trans_coeff,
            total_hlp: heat_loss_param,
            ..
        } = calc_htc_hlp(self.input.as_ref(), (&self.obscure_error_reporter).into())?;

        let heat_capacity_param = self.calc_hcp();
        let heat_loss_form_factor = self.calc_hlff();

        Ok(OutputStatic {
            heat_transfer_coefficient: heat_trans_coeff,
            heat_loss_param,
            heat_capacity_param,
            heat_loss_form_factor,
            temperature_air_internal: self.input.temp_internal_air_static_calcs(),
            temperature_air_external: self.external_conditions.air_temp_annual_daily_average_min(),
        })
    }

    fn calculate_output_summary(&self, output_core: &OutputCore) -> OutputSummary {
        let mut energy_supply_stats: IndexMap<ArcStr, OutputSummaryEnergySupply> =
            Default::default();
        for (key, result) in &output_core.results_end_user {
            let mut total_generated = 0.;
            let mut total_consumed = 0.;
            for result_value in result.values() {
                let sum_arr = precise_sum(result_value);
                if sum_arr < 0. {
                    total_generated += sum_arr.abs();
                } else {
                    total_consumed += sum_arr;
                }
            }

            let grid_to_consumption = precise_sum(&output_core.grid_to_consumption[key]);
            let generation_to_grid = precise_sum(&output_core.generation_to_grid[key]).abs();
            let storage_to_grid = precise_sum(&output_core.storage_to_grid[key]).abs();
            let gen_to_storage = precise_sum(&output_core.energy_to_storage[key]);
            let storage_to_consumption = precise_sum(&output_core.energy_from_storage[key]).abs();
            let gen_to_diverter = precise_sum(&output_core.energy_diverted[key]);
            let gen_curtailed = precise_sum(&output_core.generation_curtailed[key]);
            let total_gross_import = precise_sum(&output_core.energy_import[key]);
            let total_gross_export = precise_sum(&output_core.energy_export[key]);

            let total_energy_into_battery =
                gen_to_storage + precise_sum(&output_core.storage_from_grid[key]);
            let storage_eff = if total_energy_into_battery > 0. {
                (storage_to_consumption + storage_to_grid) / total_energy_into_battery
            } else {
                f64::NAN
            };

            energy_supply_stats.insert(
                key.clone(),
                OutputSummaryEnergySupply {
                    generation: total_generated,
                    consumption: total_consumed,
                    generation_to_consumption: output_core.energy_generated_consumed[key]
                        .iter()
                        .sum(),
                    generation_to_grid,
                    storage_to_grid,
                    grid_to_consumption,
                    net_import: total_gross_import + total_gross_export,
                    generation_to_storage: gen_to_storage,
                    storage_to_consumption,
                    grid_to_storage: precise_sum(&output_core.storage_from_grid[key]).abs(),
                    generation_to_diverter: gen_to_diverter,
                    generation_curtailed: gen_curtailed,
                    storage_efficiency: Some(storage_eff),
                    total_gross_import,
                    total_gross_export,
                },
            );
        }

        // Delivered energy by end-use and by fuel
        // TODO (from Python): Ensure end_uses not consuming fuel directly are filtered out on this report
        let mut delivered_energy_dict: IndexMap<ArcStr, IndexMap<ArcStr, f64>> =
            [("total".into(), IndexMap::from([("total".into(), 0.)]))].into();
        for (fuel, end_uses) in &output_core.results_end_user {
            // TODO (from Python) are these keys EnergySupplyType ? Why hot water source names too?
            let fuel_found_in_hot_water_sources =
                self.hot_water_sources.keys().collect_vec().contains(&fuel);

            if !fuel_found_in_hot_water_sources && fuel != "_unmet_demand" {
                delivered_energy_dict.insert(fuel.clone(), IndexMap::from([("total".into(), 0.)]));

                for (end_use, delivered_energy) in end_uses {
                    let sum_delivered_energy = precise_sum(delivered_energy);
                    if sum_delivered_energy > 0.
                        || relative_eq!(
                            sum_delivered_energy,
                            0.,
                            max_relative = 1e-09,
                            epsilon = 1e-10
                        )
                    {
                        delivered_energy_dict[fuel].insert(end_use.clone(), sum_delivered_energy);
                        delivered_energy_dict[fuel]["total"] += sum_delivered_energy;
                        delivered_energy_dict["total"]
                            .entry(end_use.clone())
                            .and_modify(|v| *v += sum_delivered_energy)
                            .or_insert(sum_delivered_energy);
                        delivered_energy_dict["total"]["total"] += sum_delivered_energy
                    };
                }
            }
        }

        let mut hot_water_demand_daily_75th_percentile_dict: IndexMap<ArcStr, f64> =
            IndexMap::new();
        let simulation_time: SimulationTime = self.simulation_time.as_ref().into();
        for hws_name in self.hot_water_sources.keys() {
            let daily_hw_demand = convert_profile_to_daily(
                &output_core
                    .hot_water_systems
                    .energy_demand_at_hot_water_source[hws_name],
                simulation_time.step,
            );
            hot_water_demand_daily_75th_percentile_dict
                .insert(hws_name.clone(), percentile(daily_hw_demand, 75));
        }

        let space_heat_demand_total =
            precise_sum(output_core.zone_data.space_heat_demand.values().flatten());
        let space_cool_demand_total =
            precise_sum(output_core.zone_data.space_cool_demand.values().flatten());
        let space_heat_demand_unmet_incremental_total = precise_sum(
            output_core
                .zone_data
                .space_heat_demand_unmet_incremental
                .values()
                .flatten(),
        );
        let space_cool_demand_unmet_incremental_total = precise_sum(
            output_core
                .zone_data
                .space_cool_demand_unmet_incremental
                .values()
                .flatten(),
        );

        OutputSummary {
            total_floor_area: self.total_floor_area,
            space_heat_demand_total,
            space_cool_demand_total,
            space_heat_demand_unmet_incremental_total,
            space_cool_demand_unmet_incremental_total,
            electricity_peak_consumption: self.calculate_peak_electricity_consumption(output_core),
            energy_supply: energy_supply_stats,
            delivered_energy: delivered_energy_dict,
            hot_water_demand_daily_75th_percentile: hot_water_demand_daily_75th_percentile_dict,
        }
    }

    /// Finds the peak electricity consumption from the simulation output.
    fn calculate_peak_electricity_consumption(
        &self,
        output_core: &OutputCore,
    ) -> OutputSummaryPeakElectricityConsumption {
        // Initialize the SimulationTime object
        let mut timestep_to_date: IndexMap<OrderedFloat<f64>, DateTime<Utc>> = Default::default();
        // Set the base for any non-leap year
        let base_time = Utc.with_ymd_and_hms(2023, 1, 1, 0, 0, 0).unwrap();
        let simulation_time: SimulationTime = self.simulation_time.as_ref().into();
        // The step must reflect hour or half hour in the year (hour 0 to hour 8759)
        // Starts on the start timestep.
        let mut step = simulation_time.start_time();
        for hours in output_core.timestep_array.iter() {
            timestep_to_date.insert(
                OrderedFloat(step),
                base_time + TimeDelta::hours(*hours as i64),
            );
            step += 1.;
        }

        // Get peak electricity consumption, and when it happens.
        // Initialize the SimulationTime object
        let start_timestep = simulation_time.start_time();
        let stepping = simulation_time.step;

        // Get Energy Supply objects with fuel type 'electricity'.
        let electricity_keys: Vec<ArcStr> = self
            .input
            .energy_supply
            .iter()
            .filter_map(|(key, value)| (value.fuel == FuelType::Electricity).then_some(key.into()))
            .collect_vec();

        // Calculate net import per timestep by adding gross import and export figures.
        // Add because export figures already negative.
        let net_import_per_timestep = (0..output_core.timestep_array.len())
            .map(|i| {
                electricity_keys
                    .iter()
                    .map(|key| {
                        output_core.energy_import[key][i] + output_core.energy_export[key][i]
                    })
                    .sum_with_accumulator::<Sum2<_>>()
            })
            .collect_vec();

        // Find peak electricity consumption
        let peak_elec_consumption = *net_import_per_timestep
            .iter()
            .max_by(|a, b| a.total_cmp(b))
            .expect("Expected to be able to find a max for a non-empty list of net imports");
        let index_peak_elec_consumption = net_import_per_timestep
            .iter()
            .position(|v| *v == peak_elec_consumption)
            .expect("Expected to be able to find the index for the peak that we just found");

        // must reflect hour or half hour in the year (hour 0 to hour 8759)
        // to work with the dictionary below timestep_to_date
        // hence + start_timestep
        let peak_step = index_peak_elec_consumption as f64 + start_timestep;
        let peak_datetime = timestep_to_date[&OrderedFloat(peak_step)];

        OutputSummaryPeakElectricityConsumption {
            peak: peak_elec_consumption,
            index: index_peak_elec_consumption,
            month: peak_datetime.month() as u8,
            day: peak_datetime.day() as u8,
            hour: ((peak_step % (24. / stepping)) * stepping),
        }
    }
}

struct HeatCoolOutputs {
    hc_output_convective: IndexMap<ArcStr, f64>,
    hc_output_radiative: IndexMap<ArcStr, f64>,
    hc_output_min: IndexMap<ArcStr, f64>,
}

// let (mut hc_output_convective, mut hc_output_radiative, hc_output_min) = self
//                 .heat_cool_system_output_min(
//                     &h_name_list_sorted_zone,
//                     &c_name_list_sorted_zone,
//                     &frac_convective_heat_zone_system,
//                     &frac_convective_cool_zone_system,
//                     z_name,
//                     simtime,
//                 )?;

#[derive(Debug, Default)]
pub struct OutputOptions {
    pub print_heat_balance: bool,
    pub detailed_output_heating_cooling: bool,
}

struct SetpointsAndConvectiveFractions {
    temp_setpnt_heat: IndexMap<ArcStr, f64>,
    temp_setpnt_cool: IndexMap<ArcStr, f64>,
    frac_convective_heat: IndexMap<ArcStr, f64>,
    frac_convective_cool: IndexMap<ArcStr, f64>,
}

#[derive(Clone, Debug)]
pub enum HotWaterResultMap {
    Float(IndexMap<ArcStr, Vec<f64>>),
    Int(IndexMap<ArcStr, Vec<usize>>),
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq)]
pub enum NumberOrDivisionByZero {
    Number(f64),
    DivisionByZero,
}

impl Display for NumberOrDivisionByZero {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}",
            match self {
                NumberOrDivisionByZero::Number(number) => Cow::Owned(format!("{}", number)),
                NumberOrDivisionByZero::DivisionByZero => Cow::Borrowed("DIV/0"),
            }
        )
    }
}

impl From<Option<f64>> for NumberOrDivisionByZero {
    fn from(value: Option<f64>) -> Self {
        match value {
            Some(value) => NumberOrDivisionByZero::Number(value),
            None => NumberOrDivisionByZero::DivisionByZero,
        }
    }
}

impl Serialize for NumberOrDivisionByZero {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        match self {
            NumberOrDivisionByZero::Number(number) => serializer.serialize_f64(*number),
            NumberOrDivisionByZero::DivisionByZero => serializer.serialize_str("DIV/0"),
        }
    }
}

enum SpaceHeatCoolSystems<'a> {
    Heat(&'a IndexMap<ArcStr, Arc<Mutex<SpaceHeatSystem>>>),
    Cool(&'a IndexMap<ArcStr, AirConditioning>),
}

impl SpaceHeatCoolSystems<'_> {
    fn in_required_period_for_name(&self, system_name: &str, simtime: Timestep) -> Option<bool> {
        match self {
            SpaceHeatCoolSystems::Heat(heat) => {
                heat[system_name].lock().in_required_period(simtime)
            }
            SpaceHeatCoolSystems::Cool(cool) => cool[system_name].in_required_period(simtime),
        }
    }
}

struct HeatCoolSystemsForZone {
    h_sorted_names: Vec<ArcStr>,
    c_sorted_names: Vec<ArcStr>,
    setpoints_and_convective_fractions: SetpointsAndConvectiveFractions,
}

pub type ColdWaterSources = IndexMap<ArcStr, Arc<ColdWaterSource>>;

fn cold_water_sources_from_input(input: &ColdWaterSourceInput) -> ColdWaterSources {
    input
        .iter()
        .map(|(source_type, source_details)| {
            (
                source_type.as_str().into(),
                Arc::from(cold_water_source_from_input_details(source_details)),
            )
        })
        .collect()
}

fn cold_water_source_from_input_details(details: &ColdWaterSourceDetails) -> ColdWaterSource {
    ColdWaterSource::new(
        details.temperatures.clone(),
        details.start_day,
        details.time_series_step,
    )
}

fn energy_supplies_from_input(
    input: &EnergySupplyInput,
    simulation_time_iterator: &SimulationTimeIterator,
    tariff_data_file: Option<&str>,
    tariff_data: Option<Arc<TariffData>>,
    external_conditions: Arc<ExternalConditions>,
) -> anyhow::Result<IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>> {
    let mut supplies: IndexMap<ArcStr, Arc<RwLock<EnergySupply>>> = IndexMap::new();

    // set up supply representing unmet demand
    supplies.insert(
        UNMET_DEMAND_SUPPLY_NAME.into(),
        Arc::new(RwLock::new(
            EnergySupplyBuilder::new(
                FuelType::UnmetDemand,
                simulation_time_iterator.total_steps(),
            )
            .build()?,
        )),
    );
    supplies.insert(
        ENERGY_FROM_ENVIRONMENT_SUPPLY_NAME.into(),
        Arc::new(RwLock::new(
            EnergySupplyBuilder::new(
                FuelType::EnergyFromEnvironment,
                simulation_time_iterator.total_steps(),
            )
            .build()?,
        )),
    );
    for (name, supply) in input {
        let energy_supply = energy_supply_from_input(
            supply,
            simulation_time_iterator,
            tariff_data_file,
            tariff_data.as_ref().map(Arc::clone),
            external_conditions.clone(),
        )?;
        supplies.insert(name.into(), energy_supply);
    }

    Ok(supplies)
}

fn energy_supply_from_input(
    input: &EnergySupplyDetails,
    simulation_time_iterator: &SimulationTimeIterator,
    tariff_file_path: Option<&str>,
    tariff_data: Option<Arc<TariffData>>,
    external_conditions: Arc<ExternalConditions>,
) -> Result<Arc<RwLock<EnergySupply>>, BuildError> {
    Ok(Arc::new(RwLock::new({
        let mut builder =
            EnergySupplyBuilder::new(input.fuel, simulation_time_iterator.total_steps());

        if let Some(battery) = input.electric_battery.as_ref() {
            let batteries = match battery {
                SingleOrMap::Single(battery) => {
                    indexmap! {"ElectricBattery".into() => ElectricBattery::from_input(
                        battery,
                        simulation_time_iterator.step_in_hours(),
                        external_conditions,
                    ).unwrap()} // TODO: while this will never fail while Error type here is Infallible/never, we need to cascade the warning here
                }
                SingleOrMap::Map(batteries) => batteries
                    .into_iter()
                    .map(|(key, battery)| {
                        (
                            key.clone(),
                            ElectricBattery::from_input(
                                battery,
                                simulation_time_iterator.step_in_hours(),
                                external_conditions.clone(),
                            )
                            .unwrap(), // TODO: while this will never fail while Error type here is Infallible/never, we need to cascade the warning here
                        )
                    })
                    .collect(),
            };
            builder = builder.with_electric_battery(batteries);
        };
        if let Some(priority) = input.priority.as_ref() {
            builder = builder.with_priority(priority.clone());
        }
        builder = builder.with_export_capable(input.is_export_capable);

        // Create supply connection of Electric Battery to Energy Supply to account for energy imported
        if input.electric_battery.as_ref().is_some_and(|battery| {
            let grid_charging_possible = match battery {
                SingleOrMap::Single(battery) => battery.grid_charging_possible,
                SingleOrMap::Map(batteries) => batteries
                    .iter()
                    .any(|(_, battery)| battery.grid_charging_possible),
            };

            grid_charging_possible
        }) {
            // Import electricity tariff data for grid import options
            let tariff_data = match tariff_data {
                Some(tariff_data) => Arc::unwrap_or_clone(tariff_data),
                None => {
                    let tariff_path = tariff_file_path.ok_or(BuildError::TariffDataNotProvided)?;
                    let tariff_file = Box::new(BufReader::new(
                        File::open(tariff_path)
                            .expect("Provided tariff file at provided path was not found"),
                    ));
                    let prices = TariffData::load_data_from_file(tariff_file)?;

                    TariffData::new(
                        simulation_time_iterator,
                        Some(0),
                        simulation_time_iterator.step_in_hours(),
                        TariffData::expand_prices_schedule(&prices)?,
                    )?
                }
            };
            builder = builder.with_tariff_data(tariff_data);
        }

        if let Some(tariff) = input.tariff.as_ref() {
            builder = builder.with_tariff_info(EnergySupplyTariffInfo {
                tariff: tariff.clone(),
                threshold_charges: input
                    .threshold_charges
                    .map(|threshold_charges| threshold_charges.to_vec()),
                threshold_prices: input
                    .threshold_prices
                    .map(|threshold_prices| threshold_prices.to_vec()),
            });
        }

        if let Some(tariff_export) = input.tariff_export.as_ref() {
            builder = builder.with_export_tariff(EnergySupplyExportTariff {
                tariff_export: tariff_export.clone(),
                threshold_charges_export: input
                    .threshold_charges_export
                    .map(|threshold_charges_export| threshold_charges_export.to_vec()),
                threshold_prices_export: input
                    .threshold_prices_export
                    .map(|threshold_prices_export| threshold_prices_export.to_vec()),
            });
        }
        if let Some(power_limit_export) = input.power_limit_export.as_ref() {
            builder = builder.with_power_limit_export(*power_limit_export);
        }
        if let Some(power_limit_battery_import) = input.power_limit_battery_import.as_ref() {
            builder = builder.with_power_limit_battery_import(*power_limit_battery_import);
        }

        builder.build()?
    })))
}

type DiverterTypes = IndexMap<ArcStr, IndexMap<ArcStr, EnergyDiverter>>;

fn diverter_from_energy_supply(
    supply: &EnergySupplyDetails,
) -> Option<SingleOrMap<EnergyDiverter>> {
    supply.diverter.clone()
}

pub(crate) type InternalGainsCollection = IndexMap<ArcStr, Gains>;

fn internal_gains_from_input(
    input: &InternalGainsInput,
    total_floor_area: f64,
    simulation_time_iterator: &SimulationTimeIterator,
) -> anyhow::Result<InternalGainsCollection> {
    input
        .iter()
        .map(|(gains_name, gains_details)| {
            Ok((
                gains_name.clone(),
                Gains::Internal(internal_gains_from_details(
                    gains_details,
                    total_floor_area,
                    simulation_time_iterator,
                )?),
            ))
        })
        .collect::<Result<_, _>>()
}

fn internal_gains_from_details(
    details: &InternalGainsDetails,
    total_floor_area: f64,
    simulation_time_iterator: &SimulationTimeIterator,
) -> Result<InternalGains, BuildError> {
    InternalGains::new(
        convert_energy_to_wm2(details, total_floor_area)?,
        details.start_day,
        details.time_series_step,
        simulation_time_iterator,
    )
    .map_err(|error| BuildError::DomainModelBuildError {
        domain_model: "internal gains",
        error: error.into(),
    })
}

fn convert_energy_to_wm2(
    internal_gains_details: &InternalGainsDetails,
    total_floor_area: f64,
) -> Result<Vec<f64>, BuildError> {
    let schedule = &internal_gains_details.schedule;
    Ok(reject_nulls(expand_numeric_schedule(schedule))
        .map_err(|_| BuildError::ExpectedNoNullValuesInSchedule("internal gains".to_string()))?
        .iter()
        .map(|energy_data| energy_data / total_floor_area)
        .collect())
}

#[derive(Debug)]
pub struct Controls {
    core: Vec<HeatSourceControl>,
    extra: IndexMap<ArcStr, Control>,
}

impl Controls {
    pub(crate) fn new(core: Vec<HeatSourceControl>, extra: IndexMap<ArcStr, Control>) -> Self {
        Self { core, extra }
    }

    pub(crate) fn get(&self, control_type: &HeatSourceControlType) -> Option<Control> {
        self.core
            .iter()
            .find(|heat_source_control| heat_source_control.has_type(*control_type))
            .map(|heat_source_control| heat_source_control.get())
    }

    pub(crate) fn get_with_string(&self, control_name: &str) -> Option<Control> {
        match control_name {
            // hard-code ways of resolving to core control types (for now)
            "hw timer" => self.get(&HeatSourceControlType::HotWaterTimer),
            "window opening" => self.get(&HeatSourceControlType::WindowOpening),
            other => self.extra.get(other).cloned(),
        }
    }

    pub(crate) fn get_setpoint_or_combination_control(
        &self,
        control_name: &str,
    ) -> Result<SetpointOrCombinationControl, BuildError> {
        let control = self
            .get_with_string(control_name)
            .ok_or_else(|| BuildError::BadControlReference(control_name.to_string()))?;

        match control {
            Control::SetpointTime(control) => Ok(SetpointOrCombinationControl::SetpointTime(control)),
            Control::CombinationTime(control) => Ok(SetpointOrCombinationControl::CombinationTime(control)),
            _ => Err(BuildError::IncompatibleControl(format!("Control {control_name} was expected to be a SetPointTimeControl or CombinationTimeControl"))),
        }
    }

    pub(crate) fn get_range_time_control(
        &self,
        control_refs: &ControlReferences,
    ) -> Result<CompositeRangeTimeControl, BuildError> {
        match control_refs {
            ControlReferences::Unified {
                control: control_name,
            } => {
                let control = self
                    .get_with_string(control_name)
                    .ok_or_else(|| BuildError::BadControlReference(control_name.to_string()))?;

                if let Control::RangeTime(range_time_control) = control {
                    Ok(range_time_control.into())
                } else {
                    Err(BuildError::IncompatibleControl(format!(
                        "Control {control_name} was expected to be a RangeTimeControl",
                    )))
                }
            }
            ControlReferences::Bounded {
                control_min,
                control_max,
            } => {
                let min: Option<ControlSetPoint> = self
                    .get_with_string(control_min)
                    .ok_or_else(|| BuildError::BadControlReference(control_min.to_string()))?
                    .into();
                let max: Option<ControlSetPoint> = self
                    .get_with_string(control_max)
                    .ok_or_else(|| BuildError::BadControlReference(control_max.to_string()))?
                    .into();

                Ok(CompositeRangeTimeControl::MinMax {
                    control_min: min.ok_or_else(|| {
                        BuildError::IncompatibleControl(format!("RangeTimeControl '{control_min}' min control was expected to be a type with a setpoint"))
                    })?,
                    control_max: max.ok_or_else(|| {
                        BuildError::IncompatibleControl(format!("RangeTimeControl '{control_max}' max control was expected to be a type with a setpoint"))
                    })?,
                })
            }
        }
    }
}

fn wwhrs_from_input(
    wwhrs: Option<&WasteWaterHeatRecovery>,
    cold_water_sources: &ColdWaterSources,
) -> anyhow::Result<IndexMap<ArcStr, Arc<Mutex<WwhrsInstantaneous>>>> {
    let mut wwhr_systems: IndexMap<ArcStr, Arc<Mutex<WwhrsInstantaneous>>> = IndexMap::from([]);
    if let Some(systems) = wwhrs {
        for (name, system) in systems {
            wwhr_systems
                .entry(name.into())
                .or_insert(Arc::new(Mutex::new(wwhr_system_from_details(
                    system.clone(),
                    cold_water_sources,
                )?)));
        }
    }

    Ok(wwhr_systems)
}

fn wwhr_system_from_details(
    system: WasteWaterHeatRecoveryDetails,
    cold_water_sources: &ColdWaterSources,
) -> anyhow::Result<WwhrsInstantaneous> {
    let cold_water_source = cold_water_sources
        .get(system.cold_water_source.as_str())
        .ok_or_else(|| {
            BuildError::BadColdWaterSourceReference(system.cold_water_source.to_string())
        })?;

    // Get efficiency data for all systems if provided
    let WasteWaterHeatRecoveryDetails {
        flow_rates,
        system_a_efficiencies,
        system_a_utilisation_factor,
        system_b_efficiencies,
        system_b_utilisation_factor,
        system_c_efficiencies,
        system_c_utilisation_factor,
        system_b_efficiency_factor,
        system_c_efficiency_factor,
        ..
    } = system;

    WwhrsInstantaneous::new(
        flow_rates,
        system_a_efficiencies,
        cold_water_source.clone(),
        system_a_utilisation_factor,
        system_b_efficiencies,
        system_b_utilisation_factor,
        system_c_efficiencies,
        system_c_utilisation_factor,
        system_b_efficiency_factor.into(),
        system_c_efficiency_factor.into(),
    )
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub(crate) enum ReportingFlag {
    Min,
    Max,
}

impl Display for ReportingFlag {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}",
            match self {
                ReportingFlag::Min => "min",
                ReportingFlag::Max => "max",
            }
        )
    }
}

fn temp_internal_air_for_zones<T: Eq + Hash>(
    zones: &IndexMap<T, Arc<Zone>>,
    total_volume: f64,
) -> f64 {
    let internal_air_temperature = zones
        .values()
        .map(|zone| zone.temp_internal_air() * zone.volume())
        .sum::<f64>();

    internal_air_temperature / total_volume
}

pub(crate) type TempInternalAirFn = Arc<dyn Fn() -> f64 + Send + Sync>;

fn shareable_fn(num: &Arc<AtomicF64>) -> TempInternalAirFn {
    let clone = num.clone();
    Arc::from(move || clone.load(Ordering::SeqCst))
}

pub(crate) type ExternalAirTempWithOffsetFn = Arc<dyn Fn(Timestep, usize) -> f64 + Send + Sync>;

pub(crate) fn external_air_temp_with_offset_fn(
    external_conditions: Arc<ExternalConditions>,
) -> ExternalAirTempWithOffsetFn {
    Arc::from(move |timestep, offset| external_conditions.air_temp_with_offset(timestep, offset))
}

pub(crate) type HeatBalanceAllResults =
    IndexMap<HeatBalanceNodeType, IndexMap<ArcStr, HeatBalanceAggregate>>;

struct SpaceHeatingCalculation {
    gains_internal_zone: IndexMap<ArcStr, f64>,
    gains_solar_zone: IndexMap<ArcStr, f64>,
    operative_temp: IndexMap<ArcStr, f64>,
    internal_air_temp: IndexMap<ArcStr, f64>,
    space_heat_demand_zone: IndexMap<ArcStr, f64>,
    space_cool_demand_zone: IndexMap<ArcStr, f64>,
    space_heat_demand_unmet_zone: IndexMap<ArcStr, f64>,
    space_cool_demand_unmet_zone: IndexMap<ArcStr, f64>,
    space_heat_provided_system: IndexMap<ArcStr, f64>,
    space_cool_provided_system: IndexMap<ArcStr, f64>,
    internal_gains_ductwork: f64,
    heat_balance_map: IndexMap<ArcStr, Option<HeatBalance>>,
}

#[derive(Clone, Copy, Deserialize_enum_str, Debug, Eq, Hash, PartialEq, Serialize_enum_str)]
pub(crate) enum ZoneResultKey {
    #[serde(rename = "internal gains")]
    InternalGains,
    #[serde(rename = "solar gains")]
    SolarGains,
    #[serde(rename = "operative temp")]
    OperativeTemp,
    #[serde(rename = "internal air temp")]
    InternalAirTemp,
    #[serde(rename = "space heat demand")]
    SpaceHeatDemand,
    #[serde(rename = "space cool demand")]
    SpaceCoolDemand,
}

impl ZoneResultKey {
    pub(crate) fn as_str(&self) -> &'static str {
        // if there's a clean way of reusing the serde deserialization map above, this would be preferable
        // but for now, this minor duplication will do
        match self {
            ZoneResultKey::InternalGains => "internal gains",
            ZoneResultKey::SolarGains => "solar gains",
            ZoneResultKey::OperativeTemp => "operative temp",
            ZoneResultKey::InternalAirTemp => "internal air temp",
            ZoneResultKey::SpaceHeatDemand => "space heat demand",
            ZoneResultKey::SpaceCoolDemand => "space cool demand",
        }
    }
}

#[derive(Clone, Copy, Deserialize_enum_str, Debug, Eq, Hash, PartialEq, Serialize_enum_str)]
pub(crate) enum HeatingCoolingSystemResultKey {
    #[serde(rename = "Heating system")]
    HeatingSystem,
    #[serde(rename = "Heating system output")]
    HeatingSystemOutput,
    #[serde(rename = "Cooling system")]
    CoolingSystem,
    #[serde(rename = "Cooling system output")]
    CoolingSystemOutput,
}

#[derive(Clone, Copy, Deserialize_enum_str, Debug, Eq, Hash, PartialEq, Serialize_enum_str)]
pub(crate) enum HotWaterResultKey {
    #[serde(rename = "Hot water demand")]
    HotWaterDemand,
    #[serde(rename = "Hot water energy demand incl pipework_loss")]
    HotWaterEnergyDemandIncludingPipeworkLoss,
    #[serde(rename = "Hot water energy demand")]
    HotWaterEnergyDemand,
    #[serde(rename = "Hot water duration")]
    HotWaterDuration,
    #[serde(rename = "Hot Water Events")]
    HotWaterEvents,
    #[serde(rename = "Pipework losses")]
    PipeworkLosses,
    #[serde(rename = "Primary pipework losses")]
    PrimaryPipeworkLosses,
    #[serde(rename = "Storage losses")]
    StorageLosses,
}

fn get_cold_water_source_ref_for_type(
    source_type: &str,
    cold_water_sources: &ColdWaterSources,
) -> Option<Arc<ColdWaterSource>> {
    cold_water_sources.get(source_type).cloned()
}

pub(crate) type EventSchedule = Vec<Option<Vec<TypedScheduleEvent>>>;

fn event_schedules_from_input(
    events: &WaterHeatingEvents,
    simulation_time_iterator: &SimulationTimeIterator,
    event_schedules_start_day: Option<u32>,
) -> anyhow::Result<EventSchedule> {
    let mut schedule: EventSchedule = vec![None; simulation_time_iterator.total_steps()];

    for (name, events) in &events.shower {
        schedule = schedule_event_from_input(
            events.iter().collect(),
            name.as_str(),
            OutletType::Shower,
            schedule,
            simulation_time_iterator,
            event_schedules_start_day,
        )?;
    }

    for (name, events) in &events.bath {
        schedule = schedule_event_from_input(
            events.iter().collect(),
            name.as_str(),
            OutletType::Bath,
            schedule,
            simulation_time_iterator,
            event_schedules_start_day,
        )?;
    }

    for (name, events) in &events.other {
        schedule = schedule_event_from_input(
            events.iter().collect(),
            name.as_str(),
            OutletType::Other,
            schedule,
            simulation_time_iterator,
            event_schedules_start_day,
        )?;
    }

    Ok(schedule)
}

fn schedule_event_from_input(
    events_input: Vec<&WaterHeatingEvent>,
    name: &str,
    event_type: OutletType,
    existing_schedule: EventSchedule,
    simulation_time_iterator: &SimulationTimeIterator,
    event_schedules_start_day: Option<u32>,
) -> anyhow::Result<EventSchedule> {
    let sim_timestep = simulation_time_iterator.step_in_hours();
    let total_timesteps = simulation_time_iterator.total_steps();

    let offset = event_schedules_start_day
        .map(|event_schedules_start_day| {
            simulation_time_iterator.time_series_idx(
                event_schedules_start_day,
                simulation_time_iterator.step_in_hours(),
            )
        })
        .transpose()?;

    expand_events(
        events_input
            .iter()
            .map(|event| ScheduleEvent::from(*event))
            .collect::<Vec<_>>(),
        sim_timestep,
        total_timesteps,
        name,
        event_type,
        existing_schedule,
        offset,
    )
}

fn thermal_bridging_from_input(input: &ThermalBridgingInput) -> ThermalBridging {
    match input {
        ThermalBridgingInput::Elements(input_bridges) => ThermalBridging::Bridges({
            let mut bridges = IndexMap::new();
            bridges.extend(input_bridges.iter().map(|(name, details)| {
                (
                    name.into(),
                    match details {
                        ThermalBridgingDetails::Linear {
                            linear_thermal_transmittance,
                            length,
                            ..
                        } => ThermalBridge::Linear {
                            linear_thermal_transmittance: *linear_thermal_transmittance,
                            length: *length,
                        },
                        ThermalBridgingDetails::Point {
                            heat_transfer_coefficient,
                        } => ThermalBridge::Point {
                            heat_transfer_coefficient: *heat_transfer_coefficient,
                        },
                    },
                )
            }));
            bridges
        }),
        ThermalBridgingInput::Number(num) => ThermalBridging::Number(*num),
    }
}

fn zone_from_input(
    input: &ZoneInput,
    zone_name: &str,
    heat_system_name_for_zone: &mut IndexMap<ArcStr, Vec<ArcStr>>,
    cool_system_name_for_zone: &mut IndexMap<ArcStr, Vec<ArcStr>>,
    external_conditions: Arc<ExternalConditions>,
    infiltration_ventilation: Arc<InfiltrationVentilation>,
    window_adjust_control: Option<ControlSetPoint>,
    controls: &Controls,
    ventilation_shield_class: &VentilationShieldClass,
    print_heat_balance: bool,
    simulation_time_iterator: &SimulationTimeIterator,
) -> Result<Zone, BuildError> {
    let heat_system_name = input.space_heat_system.clone();
    let cool_system_name = input.space_cool_system.clone();

    let heat_system_names: Vec<ArcStr> = match heat_system_name {
        SystemReference::None(_) => vec![arcstr::literal!("")], // equivalent of [None] in Python - we are using empty string to denote absence rather than using Option<ArcStr> everywhere
        SystemReference::Single(name) => vec![name],
        SystemReference::Multiple(names) => names.clone(),
    }
    .into_iter()
    .map(|name| name.to_string().into())
    .collect();

    for zone_h_name in heat_system_name_for_zone.values() {
        let zone_h_name_set: IndexSet<ArcStr> = IndexSet::from_iter(zone_h_name.iter().cloned());
        let h_overassigned: Vec<ArcStr> = IndexSet::<ArcStr>::from_iter(heat_system_names.clone())
            .intersection(&zone_h_name_set)
            .filter(|&name| !name.is_empty())
            .cloned()
            .collect_vec();
        if !h_overassigned.is_empty() {
            return Err(BuildError::SpaceHeatSystemReferencedByMultipleZones(
                h_overassigned.into_iter().join(", "),
            ));
        }
    }

    heat_system_name_for_zone.insert(zone_name.into(), heat_system_names);

    let cool_system_names: Vec<ArcStr> = match cool_system_name {
        SystemReference::None(_) => vec![arcstr::literal!("")], // equivalent of [None] in Python - we are using empty string to denote absence rather than using Option<ArcStr> everywhere
        SystemReference::Single(name) => vec![name.clone()],
        SystemReference::Multiple(names) => names.clone(),
    }
    .into_iter()
    .map(|name| name.to_string().into())
    .collect();

    for zone_c_name in cool_system_name_for_zone.values() {
        let zone_c_name_set: IndexSet<ArcStr> = IndexSet::from_iter(zone_c_name.iter().cloned());
        let c_overassigned: Vec<ArcStr> = IndexSet::<ArcStr>::from_iter(cool_system_names.clone())
            .intersection(&zone_c_name_set)
            .filter(|&name| !name.is_empty())
            .cloned()
            .collect_vec();
        if !c_overassigned.is_empty() {
            return Err(BuildError::SpaceCoolSystemReferencedByMultipleZones(
                c_overassigned.into_iter().join(", "),
            ));
        }
    }

    cool_system_name_for_zone.insert(zone_name.into(), cool_system_names);

    // Default setpoint basis to 'operative' if not provided in input
    let temp_setpnt_basis = input
        .temp_setpnt_basis
        .unwrap_or(ZoneTemperatureControlBasis::Operative);

    Zone::new(
        input.area,
        input.volume,
        input
            .building_elements
            .iter()
            .map(|(element_name, el)| {
                Ok((
                    element_name.into(),
                    building_element_from_input(
                        el,
                        element_name,
                        external_conditions.clone(),
                        controls,
                        ventilation_shield_class,
                        simulation_time_iterator,
                    )?,
                ))
            })
            .collect::<anyhow::Result<IndexMap<ArcStr, Arc<BuildingElement>>>>()?,
        thermal_bridging_from_input(&input.thermal_bridging),
        infiltration_ventilation,
        external_conditions.air_temp(simulation_time_iterator.current_iteration()),
        input.temp_setpnt_init,
        Some(temp_setpnt_basis),
        window_adjust_control,
        print_heat_balance,
        simulation_time_iterator,
    )
    .map_err(|error| BuildError::DomainModelBuildError {
        domain_model: "zone",
        error: error.into(),
    })
}

#[allow(clippy::type_complexity)]
fn infiltration_ventilation_from_input(
    zones: &ZoneDictionary,
    input: &InfiltrationVentilationInput,
    controls: &Controls,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    detailed_output_heating_cooling: bool,
    smart_air_brick_control: Option<Arc<SetpointTimeControl>>,
    vents_open_during_airtightness_test: Option<bool>,
    smart_air_brick_floor_area_fraction: f64,
) -> Result<
    (
        InfiltrationVentilation,
        Option<ControlSetPoint>,
        VentAdjustControl,
    ),
    BuildError,
> {
    let window_adjust_control = input
        .control_window_adjust
        .as_ref()
        .and_then(|ctrl_name| controls.get_with_string(ctrl_name));
    let window_adjust_control: Option<ControlSetPoint> = window_adjust_control.and_then(Into::into);

    let vent_adjust_control = match &input.vent_adjust_controls {
        VentAdjustControlReferences::Unified {
            control_vent_adjust,
        } => {
            let control = controls
                .get_with_string(control_vent_adjust)
                .ok_or_else(|| BuildError::BadControlReference(control_vent_adjust.to_string()))?;
            let range_time_control = if let Control::RangeTime(range_time_control) = control {
                range_time_control
            } else {
                return Err(BuildError::IncompatibleControl(format!("Control '{control_vent_adjust}' for vent adjusting is not a range time control")));
            };

            VentAdjustControl::Unified(range_time_control)
        }
        VentAdjustControlReferences::Bounded {
            control_vent_adjust_min,
            control_vent_adjust_max,
        } => VentAdjustControl::MinMax {
            control_min: control_vent_adjust_min
                .as_ref()
                .and_then(|ctrl| controls.get_with_string(ctrl))
                .and_then(Into::into),
            control_max: control_vent_adjust_max
                .as_ref()
                .and_then(|ctrl| controls.get_with_string(ctrl))
                .and_then(Into::into),
        },
    };

    let ventilation = InfiltrationVentilation::create(
        input,
        zones,
        detailed_output_heating_cooling,
        energy_supplies,
        controls,
        smart_air_brick_control,
        vents_open_during_airtightness_test,
        smart_air_brick_floor_area_fraction.into(),
    )?;

    Ok((ventilation, window_adjust_control, vent_adjust_control))
}

/// A variant of CompositeRangeTimeControl just used for vent adjust where the min/max variants can be optional.
#[derive(Clone, Debug)]
enum VentAdjustControl {
    Unified(Arc<RangeTimeControl>),
    MinMax {
        control_min: Option<ControlSetPoint>,
        control_max: Option<ControlSetPoint>,
    },
}

impl VentAdjustControl {
    fn setpnt(&self, timestep: Timestep) -> (Option<f64>, Option<f64>) {
        match self {
            Self::Unified(control) => control.setpnt(timestep),
            Self::MinMax {
                control_min,
                control_max,
            } => (
                control_min.as_ref().and_then(|c| c.setpnt(timestep)),
                control_max.as_ref().and_then(|c| c.setpnt(timestep)),
            ),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct CompletedVentilationLeaks {
    pub(crate) ventilation_zone_height: f64,
    pub(crate) test_pressure: f64,
    pub(crate) test_result: f64,
    pub(crate) area_roof: f64,
    pub(crate) area_facades: f64,
    pub(crate) env_area: f64,
    pub(crate) altitude: f64,
}

impl CompletedVentilationLeaks {
    pub(crate) fn complete_input(
        input: &InfiltrationVentilationInput,
        area_facades: f64,
        area_roof: f64,
    ) -> Self {
        let VentilationLeaks {
            ventilation_zone_height,
            test_pressure,
            test_result,
            env_area,
            ..
        } = input.leaks;
        Self {
            ventilation_zone_height,
            test_pressure,
            test_result,
            area_roof,
            area_facades,
            env_area,
            altitude: input.altitude,
        }
    }
}

fn building_element_from_input(
    input: &BuildingElementInput,
    element_name: &ArcStr,
    external_conditions: Arc<ExternalConditions>,
    controls: &Controls,
    ventilation_shield_class: &VentilationShieldClass,
    simulation_time_iterator: &SimulationTimeIterator,
) -> Result<Arc<BuildingElement>, BuildError> {
    Ok(Arc::from(match input {
        BuildingElementInput::Opaque {
            is_unheated_pitched_roof,
            height,
            area,
            width,
            pitch,
            solar_absorption_coeff,
            u_value_input,
            areal_heat_capacity,
            mass_distribution_class,
            orientation360: orientation,
            base_height,
            ..
        } => {
            let is_unheated_pitched_roof = if *pitch < PITCH_LIMIT_HORIZ_CEILING {
                is_unheated_pitched_roof.ok_or(BuildError::NotSpecifiedWhetherRoofIsUnheated)?
            } else {
                false
            };

            BuildingElement::Opaque(BuildingElementOpaque::new(
                *area,
                is_unheated_pitched_roof,
                *pitch,
                *solar_absorption_coeff,
                init_resistance_or_uvalue_from_input_struct(u_value_input, *pitch, element_name)?,
                *areal_heat_capacity,
                *mass_distribution_class,
                *orientation,
                *base_height,
                *height,
                *width,
                external_conditions,
            ))
        }
        BuildingElementInput::Transparent {
            height,
            width,
            u_value_input,
            pitch,
            orientation360: orientation,
            g_value,
            frame_area_fraction,
            base_height,
            shading,
            treatment,
            ..
        } => BuildingElement::Transparent(BuildingElementTransparent::new(
            *pitch,
            init_resistance_or_uvalue_from_input_struct(u_value_input, *pitch, element_name)?,
            Some(*orientation),
            *g_value,
            *frame_area_fraction,
            *base_height,
            *height,
            *width,
            Some(shading.clone()),
            treatment
                .as_ref()
                .map(|treatments| {
                    treatments
                        .iter()
                        .map(|t| {
                            WindowTreatment::from_input(
                                t,
                                controls,
                                simulation_time_iterator.current_hour(),
                            )
                        })
                        .collect::<Result<Vec<_>, _>>()
                })
                .transpose()?,
            external_conditions,
        )),
        BuildingElementInput::Ground {
            area,
            total_area,
            pitch,
            u_value,
            thermal_resistance_floor_construction,
            areal_heat_capacity,
            mass_distribution_class,
            floor_data,
            thickness_walls,
            perimeter,
            psi_wall_floor_junc,
        } => {
            let smart_air_brick_control = if let FloorData::SuspendedFloor {
                control_smart_air_brick: Some(control_smart_air_brick),
                ..
            } = floor_data
            {
                if let Control::SetpointTime(setpoint_control) = controls
                    .get_with_string(control_smart_air_brick)
                    .ok_or_else(|| {
                        BuildError::BadControlReference(control_smart_air_brick.to_string())
                    })?
                {
                    Some(setpoint_control)
                } else {
                    return Err(BuildError::IncompatibleControl(format!("Referenced smart brick control '{control_smart_air_brick}' was expected to refer to a setpoint time control")));
                }
            } else {
                None
            };

            BuildingElement::Ground(BuildingElementGround::new(
                *total_area,
                *area,
                *pitch,
                *u_value,
                *thermal_resistance_floor_construction,
                *areal_heat_capacity,
                *mass_distribution_class,
                floor_data,
                *thickness_walls,
                *perimeter,
                *psi_wall_floor_junc,
                external_conditions,
                match ventilation_shield_class {
                    VentilationShieldClass::Open => WindShieldLocation::Exposed,
                    VentilationShieldClass::Normal => WindShieldLocation::Average,
                    VentilationShieldClass::Shielded => WindShieldLocation::Sheltered,
                },
                smart_air_brick_control,
                simulation_time_iterator,
            )?)
        }
        BuildingElementInput::AdjacentConditionedSpace {
            area,
            pitch,
            u_value_input,
            areal_heat_capacity,
            mass_distribution_class,
            ..
        } => {
            BuildingElement::AdjacentConditionedSpace(BuildingElementAdjacentConditionedSpace::new(
                *area,
                *pitch,
                init_resistance_or_uvalue_from_input_struct(u_value_input, *pitch, element_name)?,
                *areal_heat_capacity,
                *mass_distribution_class,
                external_conditions,
            ))
        }
        BuildingElementInput::AdjacentUnconditionedSpace {
            area,
            pitch,
            u_value_input,
            thermal_resistance_unconditioned_space,
            areal_heat_capacity,
            mass_distribution_class,
        } => BuildingElement::AdjacentUnconditionedSpaceSimple(
            BuildingElementAdjacentUnconditionedSpaceSimple::new(
                *area,
                *pitch,
                init_resistance_or_uvalue_from_input_struct(u_value_input, *pitch, element_name)?,
                *thermal_resistance_unconditioned_space,
                *areal_heat_capacity,
                *mass_distribution_class,
                external_conditions,
            ),
        ),
        BuildingElementInput::PartyWall {
            area,
            pitch,
            u_value_input,
            party_wall_cavity_data,
            areal_heat_capacity,
            mass_distribution_class,
        } =>
        // Handle party wall with automatic or manual cavity resistance
        {
            BuildingElement::PartyWall(BuildingElementPartyWall::new(
                *area,
                *pitch,
                init_resistance_or_uvalue_from_input_struct(u_value_input, *pitch, element_name)?,
                PartyWallCavityType::from(*party_wall_cavity_data),
                party_wall_cavity_data.party_wall_lining_type(),
                party_wall_cavity_data.thermal_resistance_cavity(),
                *areal_heat_capacity,
                *mass_distribution_class,
                external_conditions,
            )?)
        }
    }))
}

fn set_up_energy_supply_unmet_demand_zones(
    unmet_demand_supply: Arc<RwLock<EnergySupply>>,
    zones: &[ArcStr],
) -> IndexMap<ArcStr, Arc<EnergySupplyConnection>> {
    let mut energy_supplies: IndexMap<ArcStr, Arc<EnergySupplyConnection>> = Default::default();

    for name in zones {
        energy_supplies.insert(
            name.into(),
            Arc::new(EnergySupply::connection(unmet_demand_supply.clone(), name.as_str()).unwrap()),
        );
    }

    energy_supplies
}

fn apply_appliance_gains_from_input(
    internal_gains_collection: &mut InternalGainsCollection,
    input: &ApplianceGainsInput,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    total_floor_area: f64,
    smart_appliance_controls: &IndexMap<ArcStr, Arc<SmartApplianceControl>>,
    simulation_time: &SimulationTimeIterator,
) -> anyhow::Result<()> {
    fn check_priority(appliance_gains: &ApplianceGainsInput) -> ApplianceGainsInput {
        let (defined_priority, priorities): (Vec<ArcStr>, Vec<isize>) = appliance_gains
            .iter()
            .filter_map(|(app, x)| x.priority.as_ref().map(|priority| (app.clone(), priority)))
            .unzip();
        let mut lowest_priority = priorities.into_iter().max().unwrap_or(0);
        let mut new_details = appliance_gains.clone();
        for appliance in appliance_gains.keys() {
            if defined_priority.contains(appliance) {
                continue;
            }
            lowest_priority += 1;
            new_details
                .get_mut(appliance)
                .unwrap()
                .priority
                .replace(lowest_priority);
        }

        new_details
    }

    let sorted_input = check_priority(input)
        .sorted_by(|_, details1, _, details2| {
            details1.priority.expect(
                "All details in the output from check_priority were expected to have a priority.",
            ).cmp(&details2.priority.expect("All details in the output from check_priority were expected to have a priority.")).reverse()
        })
        .collect::<IndexMap<_, _>>();

    for (name, gains_details) in sorted_input {
        let energy_supply_conn = EnergySupply::connection(
            energy_supplies
                .get(&gains_details.energy_supply)
                .ok_or_else(|| {
                    BuildError::BadEnergySupplyReference(gains_details.energy_supply.to_string())
                })?
                .clone(),
            &name,
        )?;

        let smart_control = gains_details
            .load_shifting
            .as_ref()
            .and_then(|load_shifting| {
                load_shifting
                    .control
                    .as_ref()
                    .and_then(|load_shifting_control| {
                        smart_appliance_controls.get(load_shifting_control)
                    })
            });

        let gains = if gains_details.events.is_some() && gains_details.standby.is_some() {
            Gains::Event(EventApplianceGains::new(
                energy_supply_conn,
                simulation_time,
                &gains_details,
                total_floor_area,
                smart_control.cloned(),
            )?)
        } else {
            Gains::Appliance(appliance_gains_from_single_input(
                &gains_details,
                energy_supply_conn,
                total_floor_area,
                simulation_time,
            )?)
        };

        internal_gains_collection.insert(name, gains);
    }

    Ok(())
}

fn appliance_gains_from_single_input(
    input: &ApplianceGainsDetails,
    energy_supply_connection: EnergySupplyConnection,
    total_floor_area: f64,
    simulation_time_iterator: &SimulationTimeIterator,
) -> Result<ApplianceGains, BuildError> {
    let total_energy_supply = reject_nulls(expand_numeric_schedule(
        input
            .schedule
            .as_ref()
            .ok_or(BuildError::InvalidApplianceGainsFieldCombination)?,
    ))
    .map_err(|_| BuildError::ExpectedNoNullValuesInSchedule("appliance gains".to_string()))?
    .iter()
    .map(|energy_data| energy_data / total_floor_area)
    .collect();

    ApplianceGains::new(
        total_energy_supply,
        input.gains_fraction,
        input.start_day,
        input.time_series_step,
        simulation_time_iterator,
        energy_supply_connection,
    )
    .map_err(|error| BuildError::DomainModelBuildError {
        domain_model: "appliance gains",
        error: error.into(),
    })
}

#[derive(Debug)]
pub(crate) enum HeatSource {
    Storage(HeatSourceWithStorageTank),
    Wet(Box<HeatSourceWet>),
}

impl HeatSource {
    pub(crate) fn setpnt(&self, simtime: Timestep) -> anyhow::Result<(Option<f64>, Option<f64>)> {
        match self {
            HeatSource::Storage(ref storage) => match storage {
                HeatSourceWithStorageTank::Immersion(imm) => Ok(imm.lock().setpnt(simtime)),
                HeatSourceWithStorageTank::Solar(ref solar) => Ok(solar.lock().setpnt(simtime)),
            },
            HeatSource::Wet(ref heat_source) => heat_source.setpnt(simtime),
        }
    }

    pub fn as_immersion_heater(&self) -> Option<Arc<Mutex<ImmersionHeater>>> {
        match self {
            HeatSource::Storage(HeatSourceWithStorageTank::Immersion(immersion)) => {
                Some(immersion.clone())
            }
            _ => None,
        }
    }
}
#[derive(Clone, Debug)]
pub(crate) enum WetHeatSource {
    HeatPump(Arc<Mutex<HeatPump>>),
    Boiler(Arc<RwLock<Boiler>>),
    DirectElectricBoiler(Arc<RwLock<DirectElectricBoiler>>),
    Hiu(Arc<Mutex<HeatNetwork>>),
    HeatBattery(HeatBattery),
}

#[derive(Clone, Debug)]
pub(crate) enum HeatBattery {
    DryCore(Arc<HeatBatteryDryCore>),
    Pcm(Arc<RwLock<HeatBatteryPcm>>),
}

impl HeatBattery {
    pub(crate) fn get_battery_losses(&self) -> f64 {
        match self {
            HeatBattery::DryCore(heat_battery) => heat_battery.get_battery_losses(),
            HeatBattery::Pcm(heat_battery) => heat_battery.read().get_battery_losses(),
        }
    }

    pub(crate) fn timestep_end(&self, simtime: Timestep) -> anyhow::Result<()> {
        match self {
            HeatBattery::DryCore(heat_battery) => heat_battery.timestep_end(simtime)?,
            HeatBattery::Pcm(heat_battery) => heat_battery.read().timestep_end(simtime)?,
        }

        Ok(())
    }

    pub(crate) fn output_detailed_results(
        &self,
        hot_water_energy_output: &IndexMap<ArcStr, Vec<ResultParamValue>>,
        hot_water_source_name_for_heat_battery_service: &IndexMap<ArcStr, ArcStr>,
    ) -> Option<(ResultsPerTimestep, ResultsAnnual)> {
        match self {
            HeatBattery::DryCore(drycore) => drycore.output_detailed_results().into(),
            HeatBattery::Pcm(pcm) => pcm
                .read()
                .output_detailed_results(
                    hot_water_energy_output,
                    hot_water_source_name_for_heat_battery_service,
                )
                .unwrap_or_else(|e| panic!("{e}"))
                .into(),
        }
    }

    pub(crate) fn energy_delivered_by_service(&self) -> IndexMap<ArcStr, f64> {
        match self {
            HeatBattery::DryCore(drycore) => drycore.energy_delivered_by_service(),
            HeatBattery::Pcm(pcm) => pcm.read().energy_delivered_by_service(),
        }
    }
}

impl WetHeatSource {
    pub(crate) fn timestep_end(&self, simtime: Timestep) -> anyhow::Result<()> {
        match self {
            WetHeatSource::HeatPump(heat_pump) => heat_pump.lock().timestep_end(simtime.index)?,
            WetHeatSource::Boiler(boiler) => boiler.write().timestep_end(simtime)?,
            WetHeatSource::DirectElectricBoiler(boiler) => boiler.write().timestep_end(simtime)?,
            WetHeatSource::Hiu(heat_network) => heat_network.lock().timestep_end(simtime.index)?,
            WetHeatSource::HeatBattery(heat_battery) => heat_battery.timestep_end(simtime)?,
        }

        Ok(())
    }

    pub(crate) fn create_service_hot_water_combi(
        &mut self,
        boiler_data: HotWaterSourceDetails,
        service_name: &str,
        temp_hot_water: f64,
        cold_feed: WaterSupply,
        keep_hot_control: Option<Arc<OnOffTimeControl>>,
    ) -> Result<BoilerServiceWaterCombi, BuildError> {
        match self {
            WetHeatSource::HeatPump(heat_pump) => heat_pump.lock().create_service_hot_water_combi(
                boiler_data,
                service_name,
                temp_hot_water,
                cold_feed,
                keep_hot_control,
            ).map_err(|error| BuildError::DomainModelBuildError { domain_model: "hot water combi boiler for heat pump", error: error.into() }),
            WetHeatSource::Boiler(ref mut boiler) => Ok(Boiler::create_service_hot_water_combi(
                boiler.clone(),
                boiler_data,
                service_name,
                temp_hot_water,
                cold_feed,
                keep_hot_control,
            ).expect("Hot water source passed in boiler heat source had not been checked for being of combi boiler type - this is a logical error")),
            WetHeatSource::DirectElectricBoiler(ref mut boiler) => {
                Ok(DirectElectricBoiler::create_service_hot_water_combi(
                    boiler.clone(),
                    service_name,
                    boiler_data,
                    temp_hot_water,
                    cold_feed,
                    keep_hot_control,
                ).expect("Hot water source passed in direct electric boiler had not been checked for being of combi boiler type - this is a logical error"))
            }
            source=> {
                Err(BuildError::InvalidHeatSourceWetForCombiBoiler(match source {
                    WetHeatSource::Hiu(_) => "HIU",
                    WetHeatSource::HeatBattery(_) => "heat battery",
                    _ => unreachable!(),
                }))
            }
        }
    }

    fn output_detailed_results(
        &self,
        hot_water_energy_output: &IndexMap<ArcStr, Vec<ResultParamValue>>,
        hot_water_source_name_for_heat_battery_service: &IndexMap<ArcStr, ArcStr>,
    ) -> Option<(ResultsPerTimestep, ResultsAnnual)> {
        match self {
            WetHeatSource::HeatPump(heat_pump) => heat_pump
                .lock()
                .output_detailed_results(
                    hot_water_energy_output,
                    hot_water_source_name_for_heat_battery_service,
                )
                .ok(),
            WetHeatSource::HeatBattery(heat_battery) => heat_battery.output_detailed_results(
                hot_water_energy_output,
                hot_water_source_name_for_heat_battery_service,
            ),
            _ => None,
        }
    }

    pub(crate) fn battery_energy_delivered_by_service(&self) -> Option<IndexMap<ArcStr, f64>> {
        if let Self::HeatBattery(battery) = self {
            battery.energy_delivered_by_service().into()
        } else {
            None
        }
    }
}

#[derive(Debug)]
pub(crate) enum HeatSystem {
    WetSystem(WetHeatSource),
    WwhrsSystem(Arc<Mutex<WwhrsInstantaneous>>),
}

impl HeatSystem {
    pub(crate) fn timestep_end(&self, simtime: Timestep) -> anyhow::Result<()> {
        match self {
            HeatSystem::WetSystem(wet_heat_source) => wet_heat_source.timestep_end(simtime),
            HeatSystem::WwhrsSystem(wwhrs) => {
                wwhrs.lock().timestep_end();
                Ok(())
            }
        }
    }
}

pub type ResultsPerTimestep =
    IndexMap<ArcStr, IndexMap<(ArcStr, Option<ArcStr>), Vec<ResultParamValue>>>;
pub type ResultsAnnual = IndexMap<ArcStr, IndexMap<(ArcStr, Option<ArcStr>), ResultParamValue>>;

#[derive(Clone, Debug, Deserialize, PartialEq)]
pub enum ResultParamValue {
    String(ArcStr),
    Number(f64),
    Boolean(bool),
    Empty,
}

impl ResultParamValue {
    pub fn as_f64(&self) -> f64 {
        match self {
            ResultParamValue::Number(num) => *num,
            _ => 0.,
        }
    }
}

impl Sum for ResultParamValue {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        // expect everything to be a number (or infer zero), return a number variant
        Self::Number(
            iter.map(|value| match value {
                ResultParamValue::Number(num) => num,
                _ => 0.,
            })
            .sum::<f64>(),
        )
    }
}

impl Add for ResultParamValue {
    type Output = ResultParamValue;

    fn add(self, rhs: Self) -> Self::Output {
        ResultParamValue::Number(self.as_f64() + rhs.as_f64())
    }
}

impl Add for &ResultParamValue {
    type Output = ResultParamValue;

    fn add(self, rhs: Self) -> Self::Output {
        ResultParamValue::Number(self.as_f64() + rhs.as_f64())
    }
}

impl AddAssign for ResultParamValue {
    fn add_assign(&mut self, rhs: Self) {
        *self = Self::Number(self.as_f64() + rhs.as_f64());
    }
}

impl Div for ResultParamValue {
    type Output = Self;

    fn div(self, rhs: Self) -> Self::Output {
        Self::Number(self.as_f64() / rhs.as_f64())
    }
}

impl PartialEq<f64> for ResultParamValue {
    fn eq(&self, other: &f64) -> bool {
        self.as_f64() == *other
    }
}

impl From<f64> for ResultParamValue {
    fn from(value: f64) -> Self {
        Self::Number(value)
    }
}

impl From<&f64> for ResultParamValue {
    fn from(value: &f64) -> Self {
        Self::Number(*value)
    }
}

impl From<bool> for ResultParamValue {
    fn from(value: bool) -> Self {
        Self::Boolean(value)
    }
}

impl From<StringOrNumber> for ResultParamValue {
    fn from(value: StringOrNumber) -> Self {
        match value {
            StringOrNumber::String(string) => Self::String(string),
            StringOrNumber::Float(number) => Self::Number(number),
            StringOrNumber::Integer(number) => Self::Number(number as f64),
        }
    }
}

impl From<&StringOrNumber> for ResultParamValue {
    fn from(value: &StringOrNumber) -> Self {
        match value {
            StringOrNumber::String(string) => Self::String(string.to_owned()),
            StringOrNumber::Float(number) => Self::Number(*number),
            StringOrNumber::Integer(number) => Self::Number(*number as f64),
        }
    }
}

impl From<ArcStr> for ResultParamValue {
    fn from(value: ArcStr) -> Self {
        Self::String(value)
    }
}

impl From<&ArcStr> for ResultParamValue {
    fn from(value: &ArcStr) -> Self {
        Self::String(value.clone())
    }
}

static EMPTY_STRING: ArcStr = arcstr::literal!("");

impl From<ResultParamValue> for StringOrNumber {
    fn from(value: ResultParamValue) -> Self {
        match value {
            ResultParamValue::String(string) => Self::String(string),
            ResultParamValue::Number(number) => Self::Float(number),
            ResultParamValue::Boolean(bool) => Self::String(bool.to_string().into()),
            ResultParamValue::Empty => Self::String(EMPTY_STRING.clone()),
        }
    }
}

impl From<&ResultParamValue> for StringOrNumber {
    fn from(value: &ResultParamValue) -> Self {
        match value {
            ResultParamValue::String(string) => Self::String(string.to_owned()),
            ResultParamValue::Number(number) => Self::Float(*number),
            ResultParamValue::Boolean(bool) => Self::String(bool.to_string().into()),
            ResultParamValue::Empty => Self::String(EMPTY_STRING.clone()),
        }
    }
}

impl<T: Into<ResultParamValue>> From<Option<T>> for ResultParamValue {
    fn from(value: Option<T>) -> Self {
        match value {
            Some(value) => value.into(),
            None => Self::Empty,
        }
    }
}

impl Display for ResultParamValue {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            ResultParamValue::String(string) => write!(f, "{}", string),
            ResultParamValue::Number(number) => write!(f, "{}", number),
            ResultParamValue::Boolean(boolean) => write!(f, "{}", boolean),
            ResultParamValue::Empty => write!(f, ""),
        }
    }
}

impl Serialize for ResultParamValue {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        match self {
            ResultParamValue::String(string) => serializer.serialize_str(string),
            ResultParamValue::Number(number) => serializer.serialize_f64(*number),
            ResultParamValue::Boolean(boolean) => serializer.serialize_bool(*boolean),
            ResultParamValue::Empty => serializer.serialize_none(),
        }
    }
}

struct HeatSourceWetDataFromInput {
    heat_source: WetHeatSource,
    internal_gains_from_heat_source_wet: Vec<(ArcStr, InternalGains)>,
    timestep_end_calcs_from_heat_sources: Vec<WetHeatSource>,
    heat_source_wet_boilers: Vec<Arc<RwLock<Boiler>>>,
    pcm_hydronic_charging_pending: Option<
        Vec<(
            ArcStr,
            Arc<HeatBatteryChargingSource>,
            HeatBatteryPcmChargingSource,
        )>,
    >,
    add_to_battery_charging_connection_names: bool,
}

fn heat_source_wet_from_input(
    name: &str,
    input: HeatSourceWetDetails,
    external_conditions: Arc<ExternalConditions>,
    simulation_time: Arc<SimulationTimeIterator>,
    mechanical_ventilations: &[Arc<MechanicalVentilation>],
    number_of_zones: usize,
    temp_internal_air_fn: TempInternalAirFn,
    controls: &Controls,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    total_floor_area: f64,
    existing_internal_gains_names: &[ArcStr],
    detailed_output_heating_cooling: bool,
) -> Result<HeatSourceWetDataFromInput, BuildError> {
    let mut internal_gains_from_heat_source_wet = vec![];
    let mut timestep_end_calcs = vec![];
    let mut heat_source_wet_boilers = vec![];
    let mut pcm_hydronic_charging_pending = None;
    let mut add_to_battery_charging_connection_names = false;
    let wet_heat_source = match &input {
        HeatSourceWetDetails::HeatPump {
            source_type,
            energy_supply_heat_network,
            energy_supply,
            boiler,
            ..
        } => {
            let throughput_exhaust_air = if source_type.is_exhaust_air() {
                // Check that ventilation system is compatible with exhaust air HP
                // the Python code here will assign to throughput_exhaust_air on the last iteration, though mech vents collection is not ordered - this may be erroneous
                // reported to BRE as possible bug https://dev.azure.com/BreGroup/SAP%2011/_workitems/edit/45508
                let mut throughput_exhaust_air: Option<f64> = Default::default();
                for mech_vent in mechanical_ventilations.iter() {
                    match mech_vent.vent_type() {
                        MechVentType::IntermittentMev
                        | MechVentType::DecentralisedContinuousMev => {
                            return Err(BuildError::IncompatibleMechanicalVentilationForHeatPump("Exhaust air heat pump does not work with Intermittent MEV or Decentralised continuous MEV."))
                        }
                        _ => {
                            throughput_exhaust_air =
                                Some(mech_vent.as_ref().design_outdoor_air_flow_rate_m3_h);
                            // In Python code data is appended here to a project instance variable called __heat_source_wet_names_requiring_overvent
                            // but this is never read, so we are leaving out the implementation here
                        }
                    }
                }
                throughput_exhaust_air
            } else {
                None
            };

            let energy_supply_heat_source = if matches!(
                source_type,
                HeatPumpSourceType::HeatNetwork
            ) {
                let energy_supply_heat_network = energy_supply_heat_network
                    .as_ref()
                    .ok_or(BuildError::HeatPumpWithHeatNetworkSourceMissingEnergySupply)?;
                Some(
                    energy_supplies
                        .get(energy_supply_heat_network)
                        .ok_or_else(|| {
                            BuildError::BadEnergySupplyReference(
                                energy_supply_heat_network.to_string(),
                            )
                        })?
                        .clone(),
                )
            } else {
                Some(energy_supplies.get(ENERGY_FROM_ENVIRONMENT_SUPPLY_NAME).expect("An energy supply representing the environment should have been set up early in the lifetime of energy_supplies.").clone())
            };

            let (boiler, cost_schedule_hybrid_hp) = if let Some(boiler) = boiler {
                let energy_supply_boiler = energy_supplies
                    .get(&boiler.energy_supply)
                    .ok_or_else(|| {
                        BuildError::BadEnergySupplyReference(boiler.energy_supply.to_string())
                    })?
                    .clone();
                let energy_supply_aux_boiler = energy_supplies
                    .get(&boiler.energy_supply_aux)
                    .ok_or_else(|| {
                        BuildError::BadEnergySupplyReference(boiler.energy_supply_aux.to_string())
                    })?
                    .clone();

                let cost_schedule_hybrid_hp = boiler.cost_schedule_hybrid.clone();

                let boiler = Arc::new(RwLock::new(Boiler::new(
                    boiler.as_ref().into(),
                    energy_supply_boiler,
                    energy_supply_aux_boiler,
                    external_conditions.clone(),
                    simulation_time.step_in_hours(),
                    name,
                )?));
                heat_source_wet_boilers.push(boiler.clone());

                timestep_end_calcs.push(WetHeatSource::Boiler(boiler.clone()));

                (Some(boiler), cost_schedule_hybrid_hp)
            } else {
                Default::default()
            };

            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn_name_auxiliary = format!("HeatPump_auxiliary: {name}");

            let heat_source = WetHeatSource::HeatPump(Arc::new(Mutex::new(HeatPump::new(
                &input,
                energy_supply,
                &energy_supply_conn_name_auxiliary,
                simulation_time.step_in_hours(),
                external_conditions.clone(),
                number_of_zones,
                throughput_exhaust_air,
                energy_supply_heat_source,
                detailed_output_heating_cooling,
                boiler,
                cost_schedule_hybrid_hp,
                temp_internal_air_fn,
                simulation_time.as_ref(),
            )?)));

            timestep_end_calcs.push(heat_source.clone());

            heat_source
        }
        HeatSourceWetDetails::Boiler {
            energy_supply,
            energy_supply_aux: energy_supply_auxiliary,
            ..
        } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_aux = energy_supplies
                .get(energy_supply_auxiliary)
                .ok_or_else(|| {
                    BuildError::BadEnergySupplyReference(energy_supply_auxiliary.to_string())
                })?
                .clone();

            let heat_source = Arc::new(RwLock::new(Boiler::new(
                input,
                energy_supply,
                energy_supply_aux,
                external_conditions.clone(),
                simulation_time.step_in_hours(),
                name,
            )?));

            heat_source_wet_boilers.push(heat_source.clone());

            let heat_source = WetHeatSource::Boiler(heat_source);

            timestep_end_calcs.push(heat_source.clone());

            heat_source
        }
        HeatSourceWetDetails::DirectElectricBoiler { energy_supply, .. } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn_name_auxiliary = ["Boiler_auxiliary: ", name].concat();
            let heat_source = WetHeatSource::DirectElectricBoiler(Arc::new(RwLock::new(
                DirectElectricBoiler::new(
                    &input,
                    energy_supply,
                    energy_supply_conn_name_auxiliary.as_str(),
                    simulation_time.step_in_hours(),
                    external_conditions.clone(),
                )?,
            )));

            timestep_end_calcs.push(heat_source.clone());

            heat_source
        }
        HeatSourceWetDetails::Hiu {
            power_max,
            hiu_daily_loss,
            building_level_distribution_losses,
            energy_supply,
            power_circ_pump,
            power_aux,
            ..
        } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn_name_auxiliary =
                ["HeatNetwork_auxiliary: ", name].concat().into();
            let energy_supply_conn_name_building_level_distribution_losses =
                ["HeatNetwork_building_level_distribution_losses: ", name]
                    .concat()
                    .into();

            let heat_network = HeatNetwork::new(
                *power_max,
                *hiu_daily_loss,
                power_circ_pump.unwrap_or(0.06),
                power_aux.unwrap_or(0.),
                *building_level_distribution_losses,
                energy_supply,
                energy_supply_conn_name_auxiliary,
                energy_supply_conn_name_building_level_distribution_losses,
                simulation_time.step_in_hours(),
            );
            let heat_network_hiu_loss = heat_network.hiu_loss();

            let heat_source = WetHeatSource::Hiu(Arc::new(Mutex::new(heat_network)));

            timestep_end_calcs.push(heat_source.clone());

            // Create list of internal gains for each hour of the year, in W / m²
            let internal_gains_hiu =
                heat_network_hiu_loss * WATTS_PER_KILOWATT as f64 / total_floor_area;
            let total_internal_gains_hiu =
                vec![internal_gains_hiu; DAYS_PER_YEAR as usize * HOURS_PER_DAY as usize];

            if existing_internal_gains_names
                .iter()
                .any(|existing_name| name == existing_name)
            {
                // NB. it should be possible to prevent this error needing to be thrown as having HIU names clashing with internal gains names is counterintuitive.
                // returning a general error for now as incidences are likely to be vanishingly rare.
                return Err(BuildError::General(anyhow!(
                    "Name '{name}' of HIU duplicates name of an existing InternalGains object"
                )));
            }

            internal_gains_from_heat_source_wet.push((
                name.into(),
                InternalGains::new(total_internal_gains_hiu, 0, 1.0, simulation_time.as_ref())?,
            ));

            heat_source
        }
        HeatSourceWetDetails::HeatBattery { battery } => {
            let heat_source = match battery {
                HeatBatteryInput::Pcm {
                    charging_config,
                    energy_supply,
                    ..
                } => {
                    let energy_supply = energy_supplies
                        .get(energy_supply)
                        .ok_or_else(|| {
                            BuildError::BadEnergySupplyReference(energy_supply.to_string())
                        })?
                        .clone();
                    let energy_supply_conn = EnergySupply::connection(energy_supply.clone(), name)?;

                    // Store hydronic source input data for post-processing after
                    // all heat_sources_wet are created (forward reference resolution)
                    let mut pcm_hydronic_sources: Vec<(ArcStr, HeatBatteryPcmChargingSource)> =
                        vec![];
                    let (heat_source_data, pcm_charge_control): (_, Option<Arc<ChargeControl>>) =
                        match charging_config {
                            PcmBatteryChargingConfiguration::RangeControl {
                                heat_source, ..
                            } => {
                                let heat_source_data: IndexMap<ArcStr, Arc<HeatBatteryChargingSource>> =
                                    heat_source
                                        .iter()
                                        .map(|(source_name, source)| {
                                            let (control_reference, schedule_unit) = match source {
                                                HeatBatteryPcmChargingSource::Electric {
                                                    control,
                                                    schedule_unit,
                                                    ..
                                                } => (control, schedule_unit),
                                                HeatBatteryPcmChargingSource::Hydronic {
                                                    control,
                                                    schedule_unit,
                                                    ..
                                                } => (control, schedule_unit),
                                            };

                                            let range_time_control = if let Control::RangeTime(
                                                range_time_control,
                                            ) =
                                                controls.get_with_string(control_reference).ok_or_else(
                                                    || {
                                                        BuildError::BadControlReference(control_reference.to_string())
                                                    },
                                                )? {
                                                range_time_control.clone()
                                            } else {
                                                return Err(BuildError::IncompatibleControl("Expected RangeTime control for PCM heat source.".to_string()));
                                            };

                                            let heat_source = (
                                                source_name.clone(),
                                                Arc::new(HeatBatteryChargingSource {
                                                    type_data: match source {
                                                        HeatBatteryPcmChargingSource::Electric { rated_charge_power, .. } => {
                                                            ChargingSourceTypeSpecificData::DirectElectric { rated_charge_power: *rated_charge_power }
                                                        }
                                                        HeatBatteryPcmChargingSource::Hydronic { temp_flow_limit_upper, flow_rate_charging_l_per_min, a, b, velocity_in_hex_tube_at_1_l_per_min_m_per_s, inlet_diameter_mm, .. } => {
                                                            ChargingSourceTypeSpecificData::HeatSourceWet {
                                                                temp_flow_max: *temp_flow_limit_upper,
                                                                flow_rate_charging_l_per_min: *flow_rate_charging_l_per_min,
                                                                hex_a: *a,
                                                                hex_b: *b,
                                                                hex_velocity_at_1_l_per_min: *velocity_in_hex_tube_at_1_l_per_min_m_per_s,
                                                                hex_capillary_diameter_m: *inlet_diameter_mm / MILLIMETRES_IN_METRE as f64,
                                                            }
                                                        }
                                                    },
                                                    control: range_time_control,
                                                    heat_source_service: Default::default(),
                                                    schedule_unit: *schedule_unit,
                                                }),
                                            );

                                            if matches!(source, HeatBatteryPcmChargingSource::Hydronic { .. }) {
                                                pcm_hydronic_sources.push((source_name.clone(), source.clone()));
                                            }

                                            Ok(heat_source)
                                        })
                                        .collect::<Result<_, _>>()?;

                                let pcm_charge_control = None;

                                // Validate that charging source schedules don't overlap.
                                // The methodology requires non-overlapping active periods
                                // to prevent simultaneous charging from multiple sources.
                                if pcm_hydronic_sources.len() > 1 {
                                    validate_no_schedule_overlap(
                                        &heat_source_data,
                                        name,
                                        simulation_time.as_ref(),
                                    )?;
                                }

                                (Some(heat_source_data), pcm_charge_control)
                            }
                            PcmBatteryChargingConfiguration::ChargeControl {
                                control_charge,
                                ..
                            } => {
                                let charge_control =
                                    controls.get_with_string(control_charge).ok_or_else(|| {
                                        BuildError::BadControlReference(control_charge.to_string())
                                    })?;

                                let charge_control = if let Control::Charge(charge_control) =
                                    charge_control
                                {
                                    charge_control
                                } else {
                                    return Err(BuildError::IncompatibleControl(format!("The control '{control_charge}' referenced by a PCM heat battery is not a charge control")));
                                };

                                (None, Some(charge_control))
                            }
                        };

                    let primary_pipework: Vec<Pipework> =
                        if let PcmBatteryChargingConfiguration::RangeControl {
                            primary_pipework: Some(primary_pipework),
                            ..
                        } = charging_config
                        {
                            primary_pipework
                                .iter()
                                .map(|pw_data| {
                                    let WaterPipework {
                                        location,
                                        internal_diameter_mm,
                                        external_diameter_mm,
                                        length,
                                        insulation_thermal_conductivity,
                                        insulation_thickness_mm,
                                        surface_reflectivity,
                                        pipe_contents,
                                    } = pw_data;

                                    Pipework::new(
                                        location.into(),
                                        *internal_diameter_mm / MILLIMETRES_IN_METRE as f64,
                                        *external_diameter_mm / MILLIMETRES_IN_METRE as f64,
                                        *length,
                                        *insulation_thermal_conductivity,
                                        *insulation_thickness_mm / MILLIMETRES_IN_METRE as f64,
                                        *surface_reflectivity,
                                        *pipe_contents,
                                    )
                                })
                                .collect::<Result<_, _>>()?
                        } else {
                            Default::default()
                        };

                    let heat_source = HeatBatteryPcm::new(
                        &input,
                        energy_supply,
                        energy_supply_conn,
                        simulation_time.as_ref(),
                        external_conditions.clone(),
                        charging_config.temp_min_useful(),
                        temp_internal_air_fn.clone(),
                        pcm_charge_control,
                        heat_source_data.clone(),
                        None,
                        None,
                        None,
                        None,
                        detailed_output_heating_cooling.into(),
                        primary_pipework.into(),
                    )?;

                    // Queue hydronic sources for post-processing connection.
                    // HeatBatteryChargingSource values are wrapped in `Arc`s, so
                    // setting heat_source_service on them later updates the
                    // same objects the battery holds.
                    if let Some(heat_source_data) = &heat_source_data {
                        let name = ArcStr::from(name);
                        let collected_pcm_hydronic_sources = pcm_hydronic_sources
                            .iter()
                            .map(|(src_name, src_data)| {
                                (
                                    name.clone(),
                                    heat_source_data[src_name].clone(),
                                    src_data.clone(),
                                )
                            })
                            .collect();
                        pcm_hydronic_charging_pending.replace(collected_pcm_hydronic_sources);
                    }

                    WetHeatSource::HeatBattery(HeatBattery::Pcm(Arc::new(RwLock::new(heat_source))))
                }
                HeatBatteryInput::DryCore {
                    control_charge,
                    energy_supply,
                    number_of_units,
                    ..
                } => {
                    let energy_supply = energy_supplies
                        .get(energy_supply)
                        .ok_or_else(|| {
                            BuildError::BadEnergySupplyReference(energy_supply.to_string())
                        })?
                        .clone();
                    let energy_supply_conn = EnergySupply::connection(energy_supply.clone(), name)?;

                    let charge_control = if let Control::Charge(control) = controls
                        .get_with_string(control_charge)
                        .ok_or_else(|| BuildError::BadControlReference(control_charge.to_string()))?
                        .clone()
                    {
                        control
                    } else {
                        return Err(BuildError::IncompatibleControl("A dry core heat battery expected its charge control '{control_charge}' to reference a charge control".into()));
                    };

                    WetHeatSource::HeatBattery(HeatBattery::DryCore(HeatBatteryDryCore::new(
                        battery,
                        charge_control,
                        energy_supply,
                        energy_supply_conn,
                        Some(*number_of_units as u32),
                        simulation_time.step_in_hours(),
                        detailed_output_heating_cooling.into(),
                    )?))
                }
            };

            // The battery's charging and auxiliary energy is recorded on the connection named
            // after the battery itself, separate from any per-service connection.
            add_to_battery_charging_connection_names = true;
            timestep_end_calcs.push(heat_source.clone());

            heat_source
        }
    };

    Ok(HeatSourceWetDataFromInput {
        heat_source: wet_heat_source,
        internal_gains_from_heat_source_wet,
        timestep_end_calcs_from_heat_sources: timestep_end_calcs,
        heat_source_wet_boilers,
        pcm_hydronic_charging_pending,
        add_to_battery_charging_connection_names,
    })
}

struct HeatSourceFromInput {
    heat_source: HeatSource,
    energy_supply_conn_name: ArcStr,
    heat_source_name_pair: Option<(ArcStr, ArcStr)>,
    heat_battery_name_for_hot_water_source: Option<ArcStr>,
}

fn heat_source_from_input(
    name: &str,
    hot_water_source_name: &str,
    input: &HeatSourceInput,
    cold_water_source: &WaterSupply,
    volume: f64,
    daily_losses: f64,
    heat_exchanger_surface_area: Option<f64>,
    wet_heat_sources: &IndexMap<ArcStr, WetHeatSource>,
    simulation_time_iterator: &SimulationTimeIterator,
    controls: &Controls,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    temp_internal_air_fn: TempInternalAirFn,
    external_conditions: Arc<ExternalConditions>,
) -> anyhow::Result<HeatSourceFromInput> {
    match input {
        HeatSourceInput::ImmersionHeater {
            power,
            controls: control_refs,
            energy_supply,
            ..
        } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn = EnergySupply::connection(energy_supply.clone(), name)?;

            let range_time_control = if let Some(control_refs) = control_refs {
                Some(controls.get_range_time_control(control_refs)?)
            } else {
                None
            };

            Ok(HeatSourceFromInput {
                heat_source: HeatSource::Storage(HeatSourceWithStorageTank::Immersion(Arc::new(
                    Mutex::new(ImmersionHeater::new(
                        *power,
                        energy_supply_conn,
                        simulation_time_iterator.step_in_hours(),
                        range_time_control,
                    )),
                ))),
                energy_supply_conn_name: name.into(),
                heat_source_name_pair: None,
                heat_battery_name_for_hot_water_source: None,
            })
        }
        HeatSourceInput::SolarThermalSystem {
            solar_cell_location,
            area_module,
            modules,
            peak_collector_efficiency,
            incidence_angle_modifier,
            first_order_hlc,
            second_order_hlc,
            collector_mass_flow_rate,
            power_pump,
            power_pump_control,
            tilt,
            orientation360: orientation,
            solar_loop_piping_hlc,
            energy_supply,
            control_max,
            ..
        } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn = EnergySupply::connection(energy_supply.clone(), name)?;
            let control_max = control_max_diverter_from_control(
                controls
                    .get_with_string(control_max)
                    .ok_or_else(|| {
                        BuildError::BadControlReference(control_max.to_string())
                    })?
            )
                .ok_or_else(|| {
                    BuildError::IncompatibleControl(format!("The control '{control_max}' was expected to be a setpoint time control or a combination control"))
                })?;

            let energy_supply_from_environment = energy_supplies
                .get(ENERGY_FROM_ENVIRONMENT_SUPPLY_NAME)
                .expect("An energy supply representing energy from the environment is expected to have been set up early in the lifetime of energy_supplies, and this needs to still hold.");
            let energy_supply_from_environment_conn =
                EnergySupply::connection(energy_supply_from_environment.clone(), name)?;
            let contents = &WATER;

            Ok(HeatSourceFromInput {
                heat_source: HeatSource::Storage(HeatSourceWithStorageTank::Solar(Arc::new(
                    Mutex::new(SolarThermalSystem::new(
                        *solar_cell_location,
                        *area_module,
                        *modules,
                        *peak_collector_efficiency,
                        *incidence_angle_modifier,
                        *first_order_hlc,
                        *second_order_hlc,
                        *collector_mass_flow_rate,
                        *power_pump,
                        *power_pump_control,
                        energy_supply_conn,
                        *tilt,
                        *orientation,
                        *solar_loop_piping_hlc,
                        external_conditions.clone(),
                        temp_internal_air_fn,
                        simulation_time_iterator.step_in_hours(),
                        control_max.into(),
                        **contents,
                        Some(energy_supply_from_environment_conn),
                    )),
                ))),
                energy_supply_conn_name: name.into(),
                heat_source_name_pair: None,
                heat_battery_name_for_hot_water_source: None,
            })
        }
        HeatSourceInput::ServiceWaterRegular {
            name,
            controls: control_refs,
            temp_flow_limit_upper,
            ..
        } => {
            let energy_supply_conn_name: ArcStr =
                format!("{name}_water_heating: {hot_water_source_name}").into();
            let heat_source_wet = wet_heat_sources
                .get(name)
                .ok_or_else(|| BuildError::BadHeatSourceWetReference(name.to_string()))?
                .clone();

            let control_refs = control_refs
                .clone()
                .ok_or_else(|| BuildError::BadControlReference(name.to_string()))?;
            let range_time_control = controls.get_range_time_control(&control_refs)?;

            let mut heat_source_wet_clone = heat_source_wet.clone();

            let heat_battery_name_for_hot_water_source: Option<ArcStr> =
                if let WetHeatSource::HeatBattery(_) = heat_source_wet {
                    Some(name.into())
                } else {
                    None
                };

            Ok(HeatSourceFromInput {
                heat_source: match heat_source_wet_clone {
                    WetHeatSource::HeatPump(heat_pump) => HeatSource::Wet(Box::new(
                        HeatSourceWet::HeatPumpWater(HeatPump::create_service_hot_water(
                            heat_pump.clone(),
                            &energy_supply_conn_name,
                            temp_flow_limit_upper.ok_or(
                                BuildError::HeatPumpHeatSourceMissingTempFlowLimitUpperField,
                            )?,
                            Some(Arc::new(cold_water_source.clone())),
                            range_time_control,
                        )?),
                    )),
                    WetHeatSource::Boiler(ref mut boiler) => HeatSource::Wet(Box::new(
                        HeatSourceWet::WaterRegular(Boiler::create_service_hot_water_regular(
                            boiler.clone(),
                            energy_supply_conn_name.as_str(),
                            range_time_control,
                        )?),
                    )),
                    WetHeatSource::DirectElectricBoiler(ref mut boiler) => {
                        HeatSource::Wet(Box::new(HeatSourceWet::WaterRegular(
                            DirectElectricBoiler::create_service_hot_water_regular(
                                boiler.clone(),
                                energy_supply_conn_name.as_str(),
                                range_time_control,
                            )?,
                        )))
                    }
                    WetHeatSource::Hiu(_heat_network) => {
                        HeatSource::Wet(Box::new(HeatSourceWet::HeatNetworkWaterStorage({
                            HeatNetwork::create_service_hot_water_storage(
                                _heat_network,
                                &energy_supply_conn_name,
                                range_time_control,
                            )
                        })))
                    }
                    WetHeatSource::HeatBattery(battery) => HeatSource::Wet(Box::new(
                        HeatSourceWet::HeatBatteryHotWater(match battery {
                            HeatBattery::DryCore(dry_core) => HeatBatteryWaterService::DryCore(
                                HeatBatteryDryCore::create_service_hot_water_regular(
                                    dry_core,
                                    &energy_supply_conn_name,
                                    range_time_control,
                                )?,
                            ),
                            HeatBattery::Pcm(pcm) => HeatBatteryWaterService::Pcm(
                                HeatBatteryPcm::create_service_hot_water_regular(
                                    pcm,
                                    &energy_supply_conn_name,
                                    range_time_control,
                                )?,
                            ),
                        }),
                    )),
                },
                energy_supply_conn_name: energy_supply_conn_name.clone(),
                heat_source_name_pair: (energy_supply_conn_name, hot_water_source_name.into())
                    .into(),
                heat_battery_name_for_hot_water_source,
            })
        }
        HeatSourceInput::HeatPumpHotWaterOnly {
            power_max,
            vol_hw_daily_average,
            tank_volume_declared,
            heat_exchanger_surface_area_declared,
            daily_losses_declared,
            ref test_data,
            energy_supply,
            controls: control_refs,
            in_use_factor_mismatch,
            tank_is_integral,
            ..
        } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn_name = name;
            let energy_supply_connection =
                EnergySupply::connection(energy_supply.clone(), energy_supply_conn_name)?;
            let control_refs = control_refs
                .clone()
                .ok_or_else(|| BuildError::BadControlReference(name.to_string()))?;
            let range_time_control = controls.get_range_time_control(&control_refs)?;

            Ok(HeatSourceFromInput {
                heat_source: HeatSource::Wet(Box::new(HeatSourceWet::HeatPumpWaterOnly(
                    HeatPumpHotWaterOnly::new(
                        *power_max,
                        energy_supply_connection,
                        test_data,
                        *vol_hw_daily_average,
                        volume,
                        daily_losses,
                        heat_exchanger_surface_area,
                        *in_use_factor_mismatch,
                        *tank_volume_declared,
                        *heat_exchanger_surface_area_declared,
                        *daily_losses_declared,
                        simulation_time_iterator.step_in_hours(),
                        range_time_control,
                        *tank_is_integral,
                    ),
                ))),
                energy_supply_conn_name: energy_supply_conn_name.into(),
                heat_source_name_pair: None,
                heat_battery_name_for_hot_water_source: None,
            })
        }
    }
}

#[derive(Clone, Debug)]
pub enum HotWaterSource {
    PreHeated(HotWaterStorageTank),
    CombiBoiler(Arc<RwLock<BoilerServiceWaterCombi>>),
    PointOfUse(Arc<PointOfUse>),
    HeatNetwork(Arc<HeatNetworkServiceWaterDirect>),
    HeatBattery(HeatBatteryHotWaterSource),
    // a slot for e.g. wrappers to add their own implementation to the model
    Wildcard(Arc<dyn HotWaterSourceBehaviour>),
    #[cfg(test)]
    Mock(HotWaterSourceMockKind),
}

pub trait HotWaterSourceBehaviour: std::fmt::Debug {
    fn get_cold_water_source(&self) -> WaterSupply;
    fn demand_hot_water(
        &self,
        usage_events: &[WaterEventResult],
        simtime: Timestep,
    ) -> anyhow::Result<f64>;
    fn get_temp_hot_water(
        &self,
        volume_required: f64,
        volume_required_already: f64,
        simtime: Timestep,
    ) -> anyhow::Result<Vec<(f64, f64)>>;
    fn internal_gains(&self) -> Option<f64> {
        None
    }
    fn get_losses_from_primary_pipework_and_storage(&self) -> (f64, f64) {
        (0., 0.)
    }
    fn is_point_of_use(&self) -> bool {
        false
    }
}

impl HotWaterSourceBehaviour for HotWaterSource {
    fn get_cold_water_source(&self) -> WaterSupply {
        match self {
            HotWaterSource::PreHeated(source) => source.ultimate_cold_water_source(),
            HotWaterSource::CombiBoiler(source) => source.read().get_cold_water_source().clone(),
            HotWaterSource::PointOfUse(source) => source.get_cold_water_source().clone(),
            HotWaterSource::HeatNetwork(source) => source.get_cold_water_source().clone(),
            HotWaterSource::HeatBattery(source) => source.get_cold_water_source().clone(),
            HotWaterSource::Wildcard(source) => source.get_cold_water_source(),
            #[cfg(test)]
            HotWaterSource::Mock(source) => source.get_cold_water_source(),
        }
    }

    fn demand_hot_water(
        &self,
        usage_events: &[WaterEventResult],
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        Ok(match self {
            HotWaterSource::PreHeated(hot_water_storage_tank) => {
                hot_water_storage_tank.demand_hot_water(usage_events, simtime)?
            }
            HotWaterSource::CombiBoiler(boiler_service_water_combi) => boiler_service_water_combi
                .write()
                .demand_hot_water(usage_events, simtime)?,
            HotWaterSource::PointOfUse(point_of_use) => {
                point_of_use.demand_hot_water(usage_events, simtime)?
            }
            HotWaterSource::HeatNetwork(heat_network_service_water_direct) => {
                heat_network_service_water_direct.demand_hot_water(usage_events, simtime)?
            }
            HotWaterSource::HeatBattery(heat_battery_hot_water_source) => {
                heat_battery_hot_water_source.demand_hot_water(usage_events, simtime)?
            }
            HotWaterSource::Wildcard(source) => source.demand_hot_water(usage_events, simtime)?,
            #[cfg(test)]
            HotWaterSource::Mock(source) => source.demand_hot_water(usage_events, simtime)?,
        })
    }

    fn get_temp_hot_water(
        &self,
        volume_required: f64,
        volume_required_already: f64,
        simtime: Timestep,
    ) -> anyhow::Result<Vec<(f64, f64)>> {
        match self {
            HotWaterSource::PreHeated(hot_water_storage_tank) => hot_water_storage_tank
                .get_temp_hot_water(volume_required, volume_required_already, simtime),
            HotWaterSource::CombiBoiler(boiler_service_water_combi) => {
                Ok(boiler_service_water_combi
                    .read()
                    .get_temp_hot_water(volume_required, Some(volume_required_already)))
            }
            HotWaterSource::PointOfUse(point_of_use) => {
                Ok(point_of_use.get_temp_hot_water(volume_required, Some(volume_required_already)))
            }
            HotWaterSource::HeatNetwork(heat_network_service_water_direct) => {
                Ok(heat_network_service_water_direct
                    .get_temp_hot_water(volume_required, Some(volume_required_already)))
            }
            HotWaterSource::HeatBattery(heat_battery_hot_water_source) => {
                heat_battery_hot_water_source.get_temp_hot_water(
                    volume_required,
                    volume_required_already,
                    simtime,
                )
            }
            HotWaterSource::Wildcard(source) => {
                source.get_temp_hot_water(volume_required, volume_required_already, simtime)
            }
            #[cfg(test)]
            HotWaterSource::Mock(source) => {
                source.get_temp_hot_water(volume_required, volume_required_already, simtime)
            }
        }
    }

    // Calls internal_gains on hot water source where available
    fn internal_gains(&self) -> Option<f64> {
        match &self {
            HotWaterSource::PreHeated(hot_water_storage_tank) => {
                hot_water_storage_tank.internal_gains()
            }
            HotWaterSource::CombiBoiler(boiler_service_water_combi) => {
                Some(boiler_service_water_combi.read().internal_gains())
            }
            HotWaterSource::PointOfUse(_) => None,
            HotWaterSource::HeatNetwork(_) => None,
            HotWaterSource::HeatBattery(_) => None,
            HotWaterSource::Wildcard(_) => None,
            #[cfg(test)]
            HotWaterSource::Mock(source) => source.internal_gains(),
        }
    }

    // Calls get_losses_from_primary_pipework_and_storage on hot water source where available, otherwise returns 0s.
    fn get_losses_from_primary_pipework_and_storage(&self) -> (f64, f64) {
        match &self {
            HotWaterSource::PreHeated(hot_water_storage_tank) => {
                hot_water_storage_tank.get_losses_from_primary_pipework_and_storage()
            }
            #[cfg(test)]
            HotWaterSource::Mock(source) => source.get_losses_from_primary_pipework_and_storage(),
            _ => (0., 0.),
        }
    }

    fn is_point_of_use(&self) -> bool {
        matches!(&self, HotWaterSource::PointOfUse(_))
    }
}

#[derive(Clone, Debug)]
pub enum HeatBatteryHotWaterSource {
    Pcm(Arc<HeatBatteryPcmServiceWaterDirect>),
    DryCore(Arc<HeatBatteryDryCoreServiceWaterDirect>),
}

impl HotWaterSourceBehaviour for HeatBatteryHotWaterSource {
    fn get_cold_water_source(&self) -> WaterSupply {
        match self {
            HeatBatteryHotWaterSource::Pcm(pcm) => pcm.get_cold_water_source().clone(),
            HeatBatteryHotWaterSource::DryCore(dry_core) => {
                dry_core.get_cold_water_source().clone()
            }
        }
    }

    fn demand_hot_water(
        &self,
        usage_events: &[WaterEventResult],
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        match self {
            HeatBatteryHotWaterSource::Pcm(pcm) => {
                pcm.demand_hot_water(usage_events.into(), simtime)
            }
            HeatBatteryHotWaterSource::DryCore(dry_core) => {
                dry_core.demand_hot_water(usage_events.into(), simtime)
            }
        }
    }

    fn get_temp_hot_water(
        &self,
        volume_required: f64,
        volume_required_already: f64,
        simtime: Timestep,
    ) -> anyhow::Result<Vec<(f64, f64)>> {
        match self {
            HeatBatteryHotWaterSource::Pcm(pcm) => {
                pcm.get_temp_hot_water(volume_required, volume_required_already.into(), simtime)
            }
            HeatBatteryHotWaterSource::DryCore(dry_core) => dry_core.get_temp_hot_water(
                volume_required,
                volume_required_already.into(),
                simtime,
            ),
        }
    }
}

struct HotWaterSourceFromInputData {
    heat_source: HotWaterSource,
    energy_conn_names: Vec<ArcStr>,
    preheated_source_names_for_service: IndexMap<ArcStr, ArcStr>,
    heat_battery_names_for_hot_water_source: Vec<ArcStr>,
}

fn hot_water_source_from_input(
    name: &str,
    input: &HotWaterSourceDetails,
    cold_water_sources: &ColdWaterSources,
    pre_heated_water_sources: &IndexMap<ArcStr, HotWaterStorageTank>,
    wet_heat_sources: &mut IndexMap<ArcStr, WetHeatSource>,
    wwhrs: &IndexMap<ArcStr, Arc<Mutex<WwhrsInstantaneous>>>,
    controls: &Controls,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    diverter_types: &DiverterTypes,
    diverters: &mut Vec<Arc<RwLock<PVDiverter>>>,
    temp_internal_air_fn: TempInternalAirFn,
    simulation_time: &SimulationTimeIterator,
    external_conditions: Arc<ExternalConditions>,
    detailed_output_heating_cooling: bool,
    used_heat_source_names: &mut IndexSet<ArcStr>,
    cold_water_sources_already_allocated: &mut IndexSet<ArcStr>,
) -> Result<HotWaterSourceFromInputData, BuildError> {
    let mut energy_supply_conn_names = vec![];
    let mut hot_water_source_name_for_service: IndexMap<ArcStr, ArcStr> = Default::default();
    let mut heat_battery_names_for_hot_water_source: Vec<ArcStr> = Default::default();
    let cloned_input = input.clone();

    let cold_water_source_for_hot_water_tank =
        |cold_water_source_type: &ArcStr,
         cold_water_sources_already_allocated: &mut IndexSet<ArcStr>|
         -> anyhow::Result<WaterSupply> {
            resolve_cold_water_source(
                cold_water_source_type,
                cold_water_sources,
                wwhrs,
                pre_heated_water_sources,
                cold_water_sources_already_allocated,
            )
        };

    let mut heat_sources_for_hot_water_tank = |cold_water_source: WaterSupply,
                                               heat_exchanger_surface_area: &Option<f64>,
                                               heat_source: &IndexMap<ArcStr, HeatSourceInput>,
                                               volume: &f64,
                                               daily_losses: &f64|
     -> Result<
        IndexMap<ArcStr, PositionedHeatSource>,
        BuildError,
    > {
        let mut heat_sources: IndexMap<ArcStr, PositionedHeatSource> = Default::default();

        let heat_exchanger_surface_area = heat_exchanger_surface_area.and_then(|surface_area| {
            heat_source
                .values()
                .any(|source| matches!(source, HeatSourceInput::HeatPumpHotWaterOnly { .. }))
                .then_some(surface_area)
        });

        // With pre-heated tanks we allow now tanks not to have a heat source as the 'cold' feed
        // could be a pre-heated source or wwhr that might be enough
        for (heat_source_name, heat_source_data) in heat_source {
            if used_heat_source_names.contains(heat_source_name) {
                return Err(BuildError::HeatSourceNamesNotUnique(
                    heat_source_name.to_string(),
                ));
            }
            used_heat_source_names.insert(heat_source_name.clone());

            let heater_position = heat_source_data.heater_position();
            let thermostat_position = match input {
                HotWaterSourceDetails::StorageTank { .. } => heat_source_data.thermostat_position(),
                HotWaterSourceDetails::SmartHotWaterTank { .. } => None,
                _ => {
                    unreachable!()
                }
            };

            let HeatSourceFromInput {
                heat_source,
                energy_supply_conn_name,
                heat_source_name_pair,
                heat_battery_name_for_hot_water_source,
            } = heat_source_from_input(
                heat_source_name.as_str(),
                name,
                heat_source_data,
                &cold_water_source,
                *volume,
                *daily_losses,
                heat_exchanger_surface_area,
                wet_heat_sources,
                simulation_time,
                controls,
                energy_supplies,
                temp_internal_air_fn.clone(),
                external_conditions.clone(),
            )?;
            let heat_source = Arc::new(Mutex::new(heat_source));

            heat_sources.insert(
                heat_source_name.clone(),
                PositionedHeatSource {
                    heat_source: heat_source.clone(),
                    heater_position,
                    thermostat_position,
                },
            );
            energy_supply_conn_names.push(energy_supply_conn_name);
            if let Some((energy_supply_conn_name, hot_water_source_name)) = heat_source_name_pair {
                hot_water_source_name_for_service
                    .insert(energy_supply_conn_name, hot_water_source_name);
            }

            if let Some(heat_battery_name_for_hot_water_source) =
                heat_battery_name_for_hot_water_source
            {
                heat_battery_names_for_hot_water_source
                    .push(heat_battery_name_for_hot_water_source);
            }
        }

        Ok(heat_sources)
    };

    let mut connect_diverter_for_hot_water_tank = |energy_supplies: IndexMap<
        ArcStr,
        Arc<RwLock<EnergySupply>>,
    >,
                                                   heat_source: &IndexMap<
        ArcStr,
        HeatSourceInput,
    >,
                                                   heat_sources: &IndexMap<
        ArcStr,
        PositionedHeatSource,
    >,
                                                   pre_heated_tank: HotWaterStorageTank|
     -> anyhow::Result<()> {
        for (heat_source_name, hs) in heat_source {
            // HeatSourceWet types do not have their own EnergySupply
            // — the energy supply is on the parent HeatSourceWet object.
            // PV diverters only connect to non-wet heat sources (e.g.
            // immersion heaters), so skip the diverter check.
            let energy_supply_name = if let Some(energy_supply_name) = hs.energy_supply_name() {
                energy_supply_name
            } else {
                // it was a HeatSourceWet type - anything else would have returned its energy supply name
                continue;
            };
            if let Some(diverter_inputs) = diverter_types.get(energy_supply_name) {
                for (diverter_name, diverter) in diverter_inputs {
                    if &diverter.heat_source == heat_source_name {
                        let energy_supply = energy_supplies
                            .get(energy_supply_name)
                            .ok_or_else(|| {
                                BuildError::BadEnergySupplyReference(energy_supply_name.to_string())
                            })?
                            .clone();

                        let positioned_heat_source = &heat_sources.get(heat_source_name);
                        let immersion_heater = positioned_heat_source
                            .unwrap()
                            .heat_source
                            .lock()
                            .as_immersion_heater();

                        if let Some(im) = immersion_heater {
                            let control_max = controls
                                .get_with_string(&diverter.control_max)
                                .and_then(control_max_diverter_from_control)
                                .ok_or_else(|| {
                                    BuildError::IncompatibleControl(format!("PV diverter control '{}' was expected to be a setpoint time control or a combination control", diverter.control_max))
                                })?;
                            let pv_diverter = PVDiverter::new(
                                &pre_heated_tank,
                                im,
                                heat_source_name.clone(),
                                control_max,
                            );
                            energy_supply
                                .write()
                                .connect_diverter(pv_diverter.clone(), diverter_name.clone().into())
                                .unwrap();
                            diverters.push(pv_diverter);
                        }
                    }
                }
            }
        }
        Ok(())
    };

    let hot_water_source = match &input {
        HotWaterSourceDetails::StorageTank { details } => {
            let cold_water_source = cold_water_source_for_hot_water_tank(
                details.cold_water_source(),
                cold_water_sources_already_allocated,
            )?;
            // At this point in the Python, the internal_diameter and external_diameter fields on
            // primary_pipework are updated, this is done in Pipework.rs in the Rust
            let primary_pipework_lst = details.primary_pipework.as_ref();
            let heat_sources = heat_sources_for_hot_water_tank(
                cold_water_source.clone(),
                &details.heat_exchanger_surface_area,
                &details.heat_source,
                &details.volume,
                &details.daily_losses,
            )?;

            let storage_tank = Arc::new(RwLock::new(StorageTank::new(
                details.volume,
                details.daily_losses,
                details.init_temp,
                cold_water_source,
                simulation_time.current_iteration(),
                heat_sources.clone(),
                temp_internal_air_fn,
                external_conditions,
                detailed_output_heating_cooling,
                Some(24),
                primary_pipework_lst,
                *WATER,
                None,
                None,
                None,
            )?));

            connect_diverter_for_hot_water_tank(
                energy_supplies.clone(),
                &details.heat_source,
                &heat_sources,
                HotWaterStorageTank::StorageTank(storage_tank.clone()),
            )?;

            HotWaterSource::PreHeated(HotWaterStorageTank::StorageTank(storage_tank))
        }
        HotWaterSourceDetails::SmartHotWaterTank { details } => {
            let cold_water_source_type = &details.cold_water_source;
            let cold_water_source = cold_water_source_for_hot_water_tank(
                cold_water_source_type,
                cold_water_sources_already_allocated,
            )?;

            // At this point in the Python, the internal_diameter and external_diameter fields on
            // primary_pipework are updated, this is done in Pipework.rs in the Rust
            let primary_pipework_lst = details.primary_pipework.as_ref();
            let heat_sources = heat_sources_for_hot_water_tank(
                cold_water_source.clone(),
                &None,
                &details.heat_source,
                &details.volume,
                &details.daily_losses,
            )?;

            if !heat_sources
                .values()
                .map(|source| source.heater_position)
                .all_equal()
            {
                return Err(BuildError::SmartHotWaterTankNeedsConsistentHeaterPosition);
            }

            let energy_supply_pump = energy_supplies[&details.energy_supply_pump].clone();
            let pump_source_name = format!("Smart_hot_water_tank_pump: {name}");
            let energy_supply_conn_pump =
                EnergySupply::connection(energy_supply_pump, &pump_source_name)?;

            let temp_setpnt_max: Arc<SetpointTimeControl> = if let Control::SetpointTime(ctrl) =
                controls
                    .get_with_string(&details.temp_setpnt_max)
                    .ok_or_else(|| {
                        BuildError::BadControlReference(details.temp_setpnt_max.to_string())
                    })? {
                ctrl.clone()
            } else {
                return Err(BuildError::IncompatibleControl(format!("A setpoint time control indicated by `temp_setpnt_max` is needed for a SmartHotWaterTank object - control '{}' was passed.", details.temp_setpnt_max)));
            };

            let smart_hot_water_tank = Arc::new(RwLock::new(SmartHotWaterTank::new(
                details.volume,
                details.daily_losses,
                details.init_temp,
                details.power_pump_kw,
                details.max_flow_rate_pump_l_per_min,
                details.temp_usable,
                temp_setpnt_max,
                cold_water_source.clone(),
                simulation_time.current_iteration(),
                heat_sources.clone(),
                temp_internal_air_fn,
                external_conditions,
                detailed_output_heating_cooling.into(),
                100.into(),
                primary_pipework_lst
                    .map(|primary_pipework| {
                        anyhow::Ok(
                            primary_pipework
                                .iter()
                                .copied()
                                .map(WaterPipework::try_from)
                                .collect::<Result<Vec<_>, _>>()?,
                        )
                    })
                    .transpose()?
                    .as_ref(),
                energy_supply_conn_pump,
                None,
            )?));

            connect_diverter_for_hot_water_tank(
                energy_supplies.clone(),
                &details.heat_source,
                &heat_sources,
                HotWaterStorageTank::SmartHotWaterTank(smart_hot_water_tank.clone()),
            )?;

            HotWaterSource::PreHeated(HotWaterStorageTank::SmartHotWaterTank(smart_hot_water_tank))
        }
        HotWaterSourceDetails::CombiBoiler {
            cold_water_source: cold_water_source_type,
            heat_source_wet: heat_source_wet_type,
            setpoint_temp,
            combi_type_specific_details,
            ..
        } => {
            let cold_water_source = resolve_cold_water_source(
                cold_water_source_type,
                cold_water_sources,
                wwhrs,
                pre_heated_water_sources,
                cold_water_sources_already_allocated,
            )?;
            let energy_supply_conn_name: ArcStr =
                [heat_source_wet_type, "_water_heating"].concat().into();
            energy_supply_conn_names.push(energy_supply_conn_name.clone());
            let heat_source_wet =
                wet_heat_sources
                    .get_mut(heat_source_wet_type)
                    .ok_or_else(|| {
                        BuildError::BadHeatSourceWetReference(heat_source_wet_type.to_string())
                    })?;

            let keep_hot_control_name = match combi_type_specific_details {
                crate::input::CombiTypeSpecificDetails::KeepHot {
                    control_keep_hot, ..
                } => control_keep_hot,
                _ => &None,
            };

            let keep_hot_control = if let Some(keep_hot_control_name) = keep_hot_control_name {
                let control = controls
                    .get_with_string(keep_hot_control_name)
                    .ok_or_else(|| {
                        BuildError::BadControlReference(keep_hot_control_name.to_string())
                    })?;

                match &control {
                    Control::OnOffTime(on_off_time_control) => Some(on_off_time_control.clone()),
                    _ => {
                        return Err(BuildError::IncompatibleControl(format!(
                            "Control {} must be an OnOffTimeControl for a Control_keep_hot",
                            keep_hot_control_name
                        )))
                    }
                }
            } else {
                None
            };

            HotWaterSource::CombiBoiler(Arc::from(RwLock::from(
                heat_source_wet.create_service_hot_water_combi(
                    cloned_input,
                    energy_supply_conn_name.as_str(),
                    *setpoint_temp,
                    cold_water_source,
                    keep_hot_control,
                )?,
            )))
        }
        HotWaterSourceDetails::PointOfUse {
            efficiency,
            cold_water_source: cold_water_source_type,
            energy_supply,
            setpoint_temp,
            ..
        } => {
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn_name = name;
            energy_supply_conn_names.push(energy_supply_conn_name.to_string().into());
            let energy_supply_conn =
                EnergySupply::connection(energy_supply.clone(), energy_supply_conn_name)?;
            let cold_water_source = resolve_cold_water_source(
                cold_water_source_type,
                cold_water_sources,
                wwhrs,
                pre_heated_water_sources,
                cold_water_sources_already_allocated,
            )?;
            HotWaterSource::PointOfUse(
                PointOfUse::new(
                    *efficiency,
                    energy_supply_conn,
                    cold_water_source,
                    *setpoint_temp,
                )
                .into(),
            )
        }
        HotWaterSourceDetails::Hiu {
            cold_water_source: cold_water_source_type,
            heat_source_wet: heat_source_wet_name,
            setpoint_temp,
            ..
        } => {
            let energy_supply_conn_name: ArcStr =
                [heat_source_wet_name, "_water_heating"].concat().into();
            energy_supply_conn_names.push(energy_supply_conn_name.clone());
            let cold_water_source = resolve_cold_water_source(
                cold_water_source_type,
                cold_water_sources,
                wwhrs,
                pre_heated_water_sources,
                cold_water_sources_already_allocated,
            )?;
            let heat_source_wet =
                wet_heat_sources
                    .get_mut(heat_source_wet_name)
                    .ok_or_else(|| {
                        BuildError::BadHeatSourceWetReference(heat_source_wet_name.to_string())
                    })?;
            let heat_network = match heat_source_wet {
                WetHeatSource::Hiu(heat_network) => heat_network.clone(),
                _ => {
                    return Err(BuildError::IncompatibleHeatSourceWet(
                        format!("Expected the referenced heat source wet entry '{heat_source_wet_name}' to be a heat network."),
                    ))
                }
            };

            HotWaterSource::HeatNetwork(
                HeatNetwork::create_service_hot_water_direct(
                    heat_network.clone(),
                    &energy_supply_conn_name,
                    (*setpoint_temp).ok_or(BuildError::HiuMissingSetpointTempField)?,
                    cold_water_source,
                )
                .into(),
            )
        }
        HotWaterSourceDetails::HeatBattery {
            cold_water_source,
            heat_source_wet: heat_source_wet_name,
            setpoint_temp,
            ..
        } => {
            let energy_supply_conn_name: ArcStr =
                format!("{}_water_heating", heat_source_wet_name).into();
            energy_supply_conn_names.push(energy_supply_conn_name.clone());
            // Record the battery supplying this hot water service, so the battery's charging
            // energy can be apportioned into the HW CoP denominator.
            heat_battery_names_for_hot_water_source.push(heat_source_wet_name.clone());
            let cold_water_source = resolve_cold_water_source(
                cold_water_source,
                cold_water_sources,
                wwhrs,
                pre_heated_water_sources,
                cold_water_sources_already_allocated,
            )?;
            let heat_source_wet = wet_heat_sources.get(heat_source_wet_name).ok_or_else(|| {
                BuildError::BadHeatSourceWetReference(heat_source_wet_name.to_string())
            })?;
            let heat_battery = match heat_source_wet {
                WetHeatSource::HeatBattery(heat_battery) => heat_battery.clone(),
                _ => return Err(BuildError::IncompatibleHeatSourceWet(
                    format!("Expected the referenced heat source wet entry '{heat_source_wet_name}' to be a heat battery."),
                )),
            };

            HotWaterSource::HeatBattery(match heat_battery {
                HeatBattery::DryCore(dry_core) => HeatBatteryHotWaterSource::DryCore(Arc::new(
                    HeatBatteryDryCore::create_service_hot_water_direct(
                        dry_core,
                        &energy_supply_conn_name,
                        *setpoint_temp,
                        cold_water_source,
                    )?,
                )),
                HeatBattery::Pcm(pcm) => HeatBatteryHotWaterSource::Pcm(Arc::new(
                    HeatBatteryPcm::create_service_hot_water_direct(
                        pcm,
                        &energy_supply_conn_name,
                        *setpoint_temp,
                        cold_water_source,
                    )?,
                )),
            })
        }
    };

    Ok(HotWaterSourceFromInputData {
        heat_source: hot_water_source,
        energy_conn_names: energy_supply_conn_names,
        preheated_source_names_for_service: hot_water_source_name_for_service,
        heat_battery_names_for_hot_water_source,
    })
}

/// Resolve a ColdWaterSource reference to its mains, pre-heated, or WWHRS feed.
///
/// A hot water source's cold feed may be a plain mains supply, a
/// PreHeatedWaterSource, or a WWHRS — all of which expose the same cold
/// water source interface (get_temp_cold_water, draw_off_water). Pre-heated
/// and WWHRS feeds may each supply only one hot water source, to avoid
/// double-counting their recovered heat; this is enforced via
/// cold_water_sources_already_allocated.
fn resolve_cold_water_source(
    cold_water_source_name: &ArcStr,
    cold_water_sources: &ColdWaterSources,
    wwhrs: &IndexMap<ArcStr, Arc<Mutex<WwhrsInstantaneous>>>,
    pre_heated_water_sources: &IndexMap<ArcStr, HotWaterStorageTank>,
    cold_water_sources_already_allocated: &mut IndexSet<ArcStr>,
) -> anyhow::Result<WaterSupply> {
    if let Some(cold_water_source) = cold_water_sources.get(cold_water_source_name) {
        return Ok(cold_water_source.into());
    }

    let cold_water_source: Option<WaterSupply> = pre_heated_water_sources
        .get(cold_water_source_name)
        .map(Into::into)
        .or(wwhrs.get(cold_water_source_name).map(Into::into));

    let cold_water_source = if let Some(cold_water_source) = cold_water_source {
        cold_water_source
    } else {
        bail!("Cold water source {cold_water_source_name} not found");
    };

    if cold_water_sources_already_allocated.contains(cold_water_source_name) {
        bail!(
            "Cannot allocate PreHeatedWaterSource or WWHRS to more than one HotWaterSource: {cold_water_source_name}"
        );
    }
    cold_water_sources_already_allocated.insert(cold_water_source_name.clone());

    Ok(cold_water_source)
}

fn cold_water_source_for_type(
    cold_water_source_type: &str,
    cold_water_sources: &ColdWaterSources,
) -> anyhow::Result<WaterSupply> {
    Ok(WaterSupply::ColdWaterSource(
        cold_water_sources
            .get(cold_water_source_type)
            .ok_or_else(|| {
                BuildError::BadColdWaterSourceReference(cold_water_source_type.to_string())
            })?
            .clone(),
    ))
}

fn space_heat_systems_from_input(
    input: &SpaceHeatSystemInput,
    controls: &Controls,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    simulation_time: &SimulationTimeIterator,
    heat_sources_wet: &IndexMap<ArcStr, WetHeatSource>,
    heat_system_names_requiring_overvent: &mut Vec<ArcStr>,
    heat_system_name_for_zone: &IndexMap<ArcStr, Vec<ArcStr>>,
    zones: &IndexMap<ArcStr, Arc<Zone>>,
    temp_internal_air_fn: TempInternalAirFn,
    heat_sources_wet_with_buffer_tank: &[ArcStr],
    external_conditions: Arc<ExternalConditions>,
    detailed_output_heating_cooling: bool,
    initial_temp: f64,
) -> Result<SpaceHeatSystemsData, BuildError> {
    let mut energy_conn_names_for_systems: IndexMap<ArcStr, ArcStr> = Default::default();
    let mut heat_battery_names_for_space_heat_systems: IndexMap<ArcStr, Vec<ArcStr>> =
        Default::default();
    let zone_heated_by_system = |heat_system_name: &ArcStr| -> Result<Arc<Zone>, BuildError> {
        for (zone_name, zone) in zones.iter() {
            if heat_system_name_for_zone
                .get(zone_name)
                .is_some_and(|x| x.contains(heat_system_name))
            {
                return Ok(zone.clone());
            }
        }
        Err(BuildError::Unexpected(format!(
            "Zone for heat system not found: {heat_system_name}"
        )))
    };
    let space_heat_systems = input
        .iter()
        .filter(|(system_name, _)| heat_system_name_for_zone.values().flatten().any(|heat_system_name| heat_system_name == system_name.as_str()))
        .map(|(system_name, space_heat_system_details)| {
            let system_name: ArcStr = system_name.to_string().into();
            let zone = zone_heated_by_system(&system_name)?;

            Ok((
                system_name.clone(),
                {
                    let space_heat_system = Arc::new(Mutex::new(match space_heat_system_details {
                        SpaceHeatSystemDetails::InstantElectricHeater {
                            energy_supply,
                            control,
                            frac_convective,
                            rated_power,
                            constant,
                            constant_per_kw,
                            exponent,
                            thermal_mass,
                            thermal_mass_per_kw
                        } => {
                            let energy_supply = energy_supplies.get(energy_supply).ok_or_else(|| {
                                BuildError::BadEnergySupplyReference(energy_supply.to_string())
                            })?.clone();
                            let energy_supply_conn_name = system_name.clone();
                            energy_conn_names_for_systems.insert(system_name.clone(), energy_supply_conn_name.clone());
                            let energy_supply_conn = EnergySupply::connection(energy_supply, energy_supply_conn_name.as_ref()).unwrap();

                            let control = controls.get_with_string(control).ok_or_else(|| {
                                BuildError::BadControlReference(control.to_string())
                            })?.into();

                            SpaceHeatSystem::Instant(InstantElecHeater::new(
                                *rated_power,
                                *frac_convective,
                                energy_supply_conn,
                                ZoneTempInternalAir(zone).as_fn(),
                                simulation_time.step_in_hours(),
                                control,
                                *constant,
                                *constant_per_kw,
                                *exponent,
                                *thermal_mass,
                                *thermal_mass_per_kw,
                                temp_internal_air_fn(),
                                None,
                            )?)
                        }
                        SpaceHeatSystemDetails::ElectricStorageHeater { pwr_in, rated_power_instant, storage_capacity, air_flow_type, frac_convective, fan_pwr, n_units, energy_supply, zone, control, control_charger, dry_core_min_output, dry_core_max_output, state_of_charge_init, .. } => {
                            let zone: ArcStr = zone.into();
                            let energy_supply = energy_supplies.get(energy_supply).ok_or_else(|| {
                                BuildError::BadEnergySupplyReference(energy_supply.to_string())
                            })?.clone();
                            let energy_supply_conn_name = system_name.clone();
                            energy_conn_names_for_systems.insert(system_name.clone(), energy_supply_conn_name.clone());
                            let energy_supply_conn = EnergySupply::connection(energy_supply, energy_supply_conn_name.as_ref()).unwrap();

                            let zone = zones.get(&zone).ok_or_else(|| {
                                BuildError::BadZoneReference(zone.to_string())
                            })?.clone();
                            let zone_setpoint_init = zone.setpnt_init();
                            let control_name = control.clone();
                            let control = controls.get_with_string(control).ok_or_else(|| {
                                BuildError::BadControlReference(control.to_string())
                            })?;
                            let control = if let Control::SetpointTime(control) = control {
                                control
                            } else {
                                return Err(BuildError::IncompatibleControl(format!("The control '{control_name}' referenced by an electric storage heater was expected to be a setpoint time control")));
                            };
                            let charge_control = controls.get_with_string(control_charger).ok_or_else(|| {
                                BuildError::BadControlReference(control_charger.to_string())
                            })?;
                            let charge_control = if let Control::Charge(control) = charge_control {
                                control
                            } else {
                                return Err(BuildError::IncompatibleControl(format!("The control '{control_name}' referenced by an electric storage heater was expected to be a charge control")));
                            };
                            SpaceHeatSystem::ElecStorage(ElecStorageHeater::new(
                                *pwr_in,
                                *rated_power_instant,
                                *storage_capacity,
                                *air_flow_type,
                                *frac_convective,
                                *fan_pwr,
                                *n_units,
                                zone_setpoint_init,
                                ZoneTempInternalAir(zone).as_fn(),
                                energy_supply_conn,
                                simulation_time,
                                control,
                                charge_control,
                                dry_core_min_output.clone(),
                                dry_core_max_output.clone(),
                                external_conditions.clone(),
                                *state_of_charge_init,
                                Some(detailed_output_heating_cooling))?,
                            )
                        }
                        SpaceHeatSystemDetails::WetDistribution { emitters, energy_supply, flow_data, bypass_fraction_recirculated, heat_source, temp_diff_emit_dsgn, control: control_name, thermal_mass, ecodesign_controller, design_flow_temp, zone, pipework, .. } => {
                            let zone: ArcStr = zone.as_str().into();
                            let heat_source_name = &heat_source.name;
                            let temp_flow_limit_upper = &heat_source.temp_flow_limit_upper;

                            let energy_supply_conn_name: ArcStr = [heat_source_name, "_space_heating: ", &system_name].concat().into();
                            energy_conn_names_for_systems.insert(system_name.clone(), energy_supply_conn_name.clone());

                            let heat_source = heat_sources_wet.get(&heat_source.name).ok_or_else(|| {
                                BuildError::BadHeatSourceWetReference(heat_source_name.to_string())
                            })?;
                            let mut with_buffer_tank = false;

                            let control = controls.get_with_string(control_name).ok_or_else(|| {
                                BuildError::BadControlReference(control_name.to_string())
                            })?;
                            let setpoint_or_combination_control = controls.get_setpoint_or_combination_control(control_name)?;

                            let heat_source_service: SpaceHeatingService =
                                match heat_source {
                                    WetHeatSource::HeatPump(heat_pump) => {
                                        // For HPs, need to know emitter type for inertia calculations
                                        let emitter_type = if emitters.iter().any(|e| matches!(e, WetEmitter::Fancoil { .. })) {
                                            HeatPumpEmitterType::FanCoils
                                        } else {
                                            HeatPumpEmitterType::RadiatorsUfh
                                        };
                                        // For HPs, checking if there's a buffer tank to inform both the service space heating
                                        // and the emitters of its presence.
                                        if heat_sources_wet_with_buffer_tank.contains(heat_source_name) {
                                            with_buffer_tank = true;
                                        }

                                        let volume_heated = total_volume_heated_by_system(zones, heat_system_name_for_zone, &system_name);

                                        let heat_source_service = HeatPump::create_service_space_heating(
                                            heat_pump.clone(),
                                            &energy_supply_conn_name,
                                            emitter_type,
                                            temp_flow_limit_upper.ok_or_else(|| anyhow!("Expected a temp_flow_limit_upper to be present for a heat pump"))?,
                                            *temp_diff_emit_dsgn,
                                            *design_flow_temp,
                                            setpoint_or_combination_control.into(),
                                            volume_heated,
                                        );

                                        if heat_pump.lock().source_is_exhaust_air() {
                                            // Record heating system as potentially requiring overventilation
                                            heat_system_names_requiring_overvent.push((system_name).clone());
                                        }
                                        SpaceHeatingService::HeatPump(heat_source_service?)
                                    }
                                    WetHeatSource::DirectElectricBoiler(boiler) => {
                                        let heat_source_service = DirectElectricBoiler::create_service_space_heating(boiler.clone(), &energy_supply_conn_name, setpoint_or_combination_control.into())?;
                                        SpaceHeatingService::Boiler(heat_source_service)
                                    }
                                    WetHeatSource::Boiler(boiler) => {
                                        let heat_source_service = Boiler::create_service_space_heating(boiler.clone(), &energy_supply_conn_name, setpoint_or_combination_control.into());
                                        SpaceHeatingService::Boiler(heat_source_service)
                                    }
                                    WetHeatSource::Hiu(heat_network) => {
                                        let control: Option<ControlSetPoint> = control.into();

                                        let heat_source_service = HeatNetwork::create_service_space_heating(
                                            heat_network.clone(),
                                            &energy_supply_conn_name,
                                            control.ok_or_else(|| {
                                                BuildError::IncompatibleControl("An HIU expected to be passed a control that can be used as a setpoint control".to_string())
                                            })?,
                                        );
                                        SpaceHeatingService::HeatNetwork(heat_source_service)
                                    }
                                    WetHeatSource::HeatBattery(heat_battery) => {
                                        SpaceHeatingService::HeatBattery(match heat_battery {
                                            HeatBattery::DryCore(dry_core) => HeatBatteryServiceSpace::DryCore(
                                                {
                                                    let control = if let Control::SetpointTime(control) = control {
                                                        control
                                                    } else {
                                                        return Err(BuildError::IncompatibleControl("A dry core heat battery expected to be passed a control that can be used as a setpoint control".into()));
                                                    };

                                                    HeatBatteryDryCore::create_service_space_heating(
                                                        dry_core.clone(),
                                                        &energy_supply_conn_name,
                                                        Some(control.into()),
                                                    )?
                                                }
                                            ),
                                            HeatBattery::Pcm(pcm) =>
                                                HeatBatteryServiceSpace::Pcm(
                                                    HeatBatteryPcm::create_service_space_heating(
                                                        pcm.clone(),
                                                        &energy_supply_conn_name,
                                                        control_max_diverter_from_control(control)
                                                            .ok_or_else(|| {
                                                                BuildError::IncompatibleControl("A PCM heat battery expected to be passed a control that was either a setpoint time control or a combination control".to_string())
                                                            })?,
                                                    )?
                                                )
                                        })
                                    }
                                };

                            if matches!(heat_source, WetHeatSource::HeatBattery(_)) {
                                // Record that this space heating system is supplied by the battery, so the
                                // battery's charging energy can be apportioned into the space heat CoP denominator.
                                heat_battery_names_for_space_heat_systems.entry(system_name.clone()).or_default().push(heat_source_name.clone());
                            }

                            let energy_supply_fc_conn = if energy_supply.is_none() {
                                None
                            } else {
                                let energy_supply_name = energy_supply.clone().unwrap();
                                let energy_supply = energy_supplies.get(&energy_supply_name).ok_or_else(|| {
                                    BuildError::BadEnergySupplyReference(energy_supply_name.to_string())
                                })?.clone();
                                let energy_supply_fc_conn_name: ArcStr = format!("FC_fan {system_name}").into();
                                Some(Arc::new(EnergySupply::connection(energy_supply, energy_supply_fc_conn_name.as_ref()).unwrap()))
                            };

                            let space_heater = Emitters::new(
                                *thermal_mass,
                                emitters,
                                pipework,
                                *temp_diff_emit_dsgn,
                                matches!(flow_data, FlowData::Variable {..}),
                                if let FlowData::Design { design_flow_rate, .. } = flow_data {
                                    Some(*design_flow_rate)
                                } else {
                                    None
                                },
                                if let FlowData::Variable { min_flow_rate, .. } = flow_data {
                                    Some(*min_flow_rate)
                                } else {
                                    None
                                },
                                if let FlowData::Variable { max_flow_rate, .. } = flow_data {
                                    Some(*max_flow_rate)
                                } else {
                                    None
                                },
                                *bypass_fraction_recirculated,
                                Arc::new(RwLock::new(heat_source_service)),
                                zones.get(&zone).ok_or_else(|| {
                                    BuildError::BadZoneReference(zone.to_string())
                                })?.clone(),
                                // zone area
                                external_conditions.clone(),
                                *ecodesign_controller,
                                *design_flow_temp,
                                initial_temp,
                                simulation_time.total_steps(),
                                energy_supply_fc_conn,
                                detailed_output_heating_cooling.into(),
                                with_buffer_tank.into(),
                            )?;
                            SpaceHeatSystem::WetDistribution(space_heater.into())
                        }
                        SpaceHeatSystemDetails::WarmAir {
                            frac_convective,
                            heat_source,
                            control: control_name,
                            ..
                        } => {
                            let heat_source_name = &heat_source.name;
                            let energy_supply_conn_name: ArcStr = [heat_source_name, "_space_heating: ", &system_name].concat().into();
                            energy_conn_names_for_systems.insert(system_name.clone(), energy_supply_conn_name.clone());
                            let heat_source = heat_sources_wet.get(&heat_source.name).ok_or_else(|| {
                                BuildError::BadHeatSourceWetReference(heat_source_name.to_string())
                            })?;

                            let setpoint_or_combination_control = controls.get_setpoint_or_combination_control(control_name)?;

                            match heat_source {
                                WetHeatSource::HeatPump(heat_pump) => {
                                    if heat_pump.lock().source_is_exhaust_air() {
                                        heat_system_names_requiring_overvent.push(system_name.clone());
                                    }
                                    let volume_heated = total_volume_heated_by_system(zones, heat_system_name_for_zone, &system_name);
                                    SpaceHeatSystem::WarmAir(HeatPump::create_service_space_heating_warm_air(heat_pump.clone(), &energy_supply_conn_name, setpoint_or_combination_control.into(), *frac_convective, volume_heated)?)
                                }
                                _ => panic!("The heat source referenced by details about warm air space heating with the name '{heat_source_name}' was expected to be a heat pump."),
                            }
                        }
                        SpaceHeatSystemDetails::DryElectricUnderfloorHeater { energy_supply, control, frac_convective, rated_power, emitter_floor_area, exponent, constant_fields, thermal_mass_fields } => {
                            let energy_supply_conn_name = system_name.as_str();
                            energy_conn_names_for_systems.insert(system_name.clone(), energy_supply_conn_name.into());
                            let energy_supply = energy_supplies.get(energy_supply).ok_or_else(|| {
                                BuildError::BadEnergySupplyReference(energy_supply.to_string())
                            })?.clone();
                            let zone_area = zone.area();

                            let control = controls.get_with_string(control).ok_or_else(|| {
                                BuildError::BadControlReference(control.to_string())
                            })?;
                            let control = Option::<SetpointOrCombinationControl>::from(control).ok_or_else(|| {
                                BuildError::IncompatibleControl(format!("UFH '{system_name}' references a control that should be a setpoint or combination control."))
                            })?;

                            let (c, c_per_m2) = match constant_fields {
                                UnderfloorHeaterConstantFields::Absolute { constant } => (Some(*constant), None),
                                UnderfloorHeaterConstantFields::PerArea { constant_per_m2 } => (None, Some(*constant_per_m2)),
                            };
                            let (thermal_mass, thermal_mass_per_m2) = match thermal_mass_fields {
                                UnderfloorHeaterThermalMassFields::Absolute { thermal_mass } => (Some(*thermal_mass), None),
                                UnderfloorHeaterThermalMassFields::PerArea { thermal_mass_per_m2 } => (None, Some(*thermal_mass_per_m2)),
                            };

                            SpaceHeatSystem::Ufh(Arc::new(DryElectricUnderfloorHeating::new(
                                *rated_power,
                                *emitter_floor_area,
                                *frac_convective,
                                EnergySupply::connection(energy_supply, energy_supply_conn_name)?,
                                ZoneTempInternalAir(zone).as_fn(),
                                zone_area,
                                simulation_time.step_in_hours(),
                                control,
                                c,
                                c_per_m2,
                                *exponent,
                                thermal_mass,
                                thermal_mass_per_m2,
                                temp_internal_air_fn().into(),
                            )?))
                        }
                    }));

                    let total_emitter_floor_area: Option<f64> = match space_heat_system.lock().deref() {
                        SpaceHeatSystem::WetDistribution(emitters) => emitters.total_emitter_floor_area().into(),
                        SpaceHeatSystem::Ufh(ufh) => ufh.total_emitter_floor_area().into(),
                        _ => None,
                    };

                    if let Some(total_emitter_floor_area) = total_emitter_floor_area {
                        let zone = zone_heated_by_system(&system_name)?;
                        zone.add_ufh_floor_area(total_emitter_floor_area)?;
                    }

                    space_heat_system
                },
            ))
        })
        .collect::<Result<IndexMap<_, _>, _>>()?;
    Ok(SpaceHeatSystemsData {
        space_heat_systems,
        energy_conn_names_for_systems,
        heat_battery_names_for_space_heat_systems,
    })
}

#[derive(Default)]
struct SpaceHeatSystemsData {
    space_heat_systems: IndexMap<ArcStr, Arc<Mutex<SpaceHeatSystem>>>,
    energy_conn_names_for_systems: IndexMap<ArcStr, ArcStr>,
    heat_battery_names_for_space_heat_systems: IndexMap<ArcStr, Vec<ArcStr>>,
}

fn space_cool_systems_from_input(
    input: &SpaceCoolSystemInput,
    cool_system_names_for_zone: Vec<&str>,
    controls: &Controls,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    simulation_time_iterator: &SimulationTimeIterator,
) -> anyhow::Result<IndexMap<ArcStr, AirConditioning>> {
    input
        .iter()
        .filter(|(system_name, _)| cool_system_names_for_zone.contains(&system_name.as_str()))
        .map(|(system_name, space_cool_system_details)| {
            if !matches!(
                space_cool_system_details,
                SpaceCoolSystemDetails::AirConditioning { .. }
            ) {
                unreachable!(
                    "There are no known space cool system types other than air conditioning."
                )
            }
            let SpaceCoolSystemDetails::AirConditioning {
                cooling_capacity,
                efficiency,
                frac_convective,
                control,
                energy_supply,
                ..
            } = space_cool_system_details;
            let energy_supply = energy_supplies
                .get(energy_supply)
                .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                .clone();
            let energy_supply_conn_name: ArcStr = system_name.into();
            let energy_supply_conn =
                EnergySupply::connection(energy_supply, energy_supply_conn_name.as_ref()).unwrap();
            let control: Option<ControlSetPoint> = controls
                .get_with_string(control)
                .ok_or_else(|| BuildError::BadControlReference(control.to_string()))?
                .into();

            Ok((
                energy_supply_conn_name,
                AirConditioning::new(
                    *cooling_capacity,
                    *efficiency,
                    *frac_convective,
                    energy_supply_conn,
                    simulation_time_iterator.step_in_hours(),
                    control.ok_or_else(|| {
                        BuildError::IncompatibleControl(
                            "An air conditioning system expected a control with a setpoint"
                                .to_string(),
                        )
                    })?,
                ),
            ))
        })
        .collect::<anyhow::Result<IndexMap<_, _>>>()
}

fn on_site_generation_from_input(
    input: &OnSiteGenerationInput,
    energy_supplies: &mut IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    external_conditions: Arc<ExternalConditions>,
    simulation_time_iterator: &SimulationTimeIterator,
) -> anyhow::Result<IndexMap<ArcStr, PhotovoltaicSystem>> {
    input
        .iter()
        .map(|(name, generation_details)| {
            Ok((name.into(), {
                let (
                    panels,
                    inverter_peak_power_dc,
                    inverter_peak_power_ac,
                    inverter_is_inside,
                    inverter_type,
                    energy_supply,
                ) = match generation_details {
                    PhotovoltaicInputs::DeprecatedStyle(PhotovoltaicSystemInput {
                        peak_power,
                        ventilation_strategy,
                        pitch,
                        orientation360: orientation,
                        base_height,
                        height,
                        width,
                        energy_supply,
                        shading,
                        inverter_peak_power_dc,
                        inverter_peak_power_ac,
                        inverter_is_inside,
                        inverter_type,
                        ..
                    }) => (
                        vec![PhotovoltaicPanel::new(
                            *peak_power,
                            *ventilation_strategy,
                            *pitch,
                            *orientation,
                            *base_height,
                            *height,
                            *width,
                            simulation_time_iterator.step_in_hours(),
                            shading.to_vec(),
                        )],
                        *inverter_peak_power_dc,
                        *inverter_peak_power_ac,
                        *inverter_is_inside,
                        *inverter_type,
                        energy_supply,
                    ),
                    PhotovoltaicInputs::WithPanels(PhotovoltaicSystemWithPanelsInput {
                        energy_supply,
                        inverter_is_inside,
                        inverter_peak_power_ac,
                        inverter_peak_power_dc,
                        inverter_type,
                        panels,
                        ..
                    }) => (
                        panels
                            .iter()
                            .map(|panel| {
                                PhotovoltaicPanel::new(
                                    panel.peak_power,
                                    panel.ventilation_strategy,
                                    panel.pitch,
                                    panel.orientation360,
                                    panel.base_height,
                                    panel.height,
                                    panel.width,
                                    simulation_time_iterator.step_in_hours(),
                                    panel.shading.to_vec(),
                                )
                            })
                            .collect(),
                        *inverter_peak_power_dc,
                        *inverter_peak_power_ac,
                        *inverter_is_inside,
                        *inverter_type,
                        energy_supply,
                    ),
                };

                let energy_supply = energy_supplies
                    .get(energy_supply)
                    .ok_or_else(|| BuildError::BadEnergySupplyReference(energy_supply.to_string()))?
                    .clone();
                let energy_supply_conn = EnergySupply::connection(energy_supply, name).unwrap();
                let inverter = Inverter::new(
                    energy_supply_conn,
                    simulation_time_iterator.step_in_hours(),
                    inverter_peak_power_dc,
                    inverter_peak_power_ac,
                    inverter_is_inside,
                    inverter_type,
                );
                PhotovoltaicSystem::new(external_conditions.clone(), panels, inverter)
            }))
        })
        .collect::<anyhow::Result<IndexMap<_, _>>>()
}

fn total_volume_heated_by_system(
    zones: &IndexMap<ArcStr, Arc<Zone>>,
    heat_system_name_for_zone: &IndexMap<ArcStr, Vec<ArcStr>>,
    heat_system_name: &str,
) -> f64 {
    zones
        .iter()
        .filter_map(|(z_name, zone)| {
            if let Some(system_names) = heat_system_name_for_zone.get(z_name) {
                (system_names.iter().any(|name| heat_system_name == name)).then(|| zone.volume())
            } else {
                None
            }
        })
        .sum_with_accumulator::<Sum2<_>>()
}

fn required_vent_data_from_input(input: &ControlInput) -> anyhow::Result<Option<RequiredVentData>> {
    input
        .extra
        .get("_required_vent") // NB. this is a special value denoting the dwelling's required ventilation rate (in air changes per hour), not as an ordinary control. Upstream Python anticipates making this much more explicit.
        .map(|ctrl| {
            anyhow::Ok(RequiredVentData {
                schedule: reject_nulls(expand_numeric_schedule(ctrl.numeric_schedule()?))?,
                start_day: ctrl.start_day()?,
                time_series_step: ctrl.time_series_step()?,
            })
        })
        .transpose()
}

#[derive(Clone, Debug)]
struct RequiredVentData {
    schedule: Vec<f64>,
    start_day: u32,
    time_series_step: f64,
}

fn extract_smart_air_brick_data(zone_input: &ZoneDictionary) -> anyhow::Result<SmartAirBrickData> {
    let (
        mut smart_air_brick_control_name,
        mut vents_open_during_airtightness_test,
        mut total_smart_air_brick_floor_area,
        mut total_external_floor_area,
    ): (Option<ArcStr>, Option<bool>, f64, f64) = Default::default();

    for (zone_name, zone_data) in zone_input {
        let mut smart_air_brick_count_in_zone = 0usize;
        for building_element in zone_data.building_elements.values() {
            if let BuildingElementInput::Ground {
                area, floor_data, ..
            } = building_element
            {
                total_external_floor_area += *area;

                if let FloorData::SuspendedFloor {
                    control_smart_air_brick: Some(control_smart_air_brick),
                    vents_open_during_airtightness_test: vents_open_during_airtightness_test_input,
                    ..
                } = floor_data
                {
                    let this_ctrl_name = control_smart_air_brick;

                    smart_air_brick_count_in_zone += 1;

                    if smart_air_brick_count_in_zone > 1 {
                        bail!("Only one smart air brick system is supported per zone, but multiple were specified in zone '{zone_name}'.");
                    }

                    let this_test_condition =
                        vents_open_during_airtightness_test_input.as_ref().copied();

                    // check consistency with any previously found smart air brick system
                    if let Some(smart_air_brick_control_name) =
                        smart_air_brick_control_name.as_ref()
                    {
                        if this_ctrl_name != smart_air_brick_control_name {
                            bail!("All smart air brick systems must reference the same control, but zone '{zone_name}' references '{this_ctrl_name}' instead of '{smart_air_brick_control_name}'");
                        }
                        if this_test_condition != vents_open_during_airtightness_test {
                            bail!("All smart air brick systems must have the same setting for whether vents are open during airtightness testing, but zone '{zone_name}' has a different value");
                        }
                    } else {
                        smart_air_brick_control_name.replace(this_ctrl_name.clone());
                        vents_open_during_airtightness_test = this_test_condition;
                    }

                    // ccumulate floor area with smart air bricks
                    total_smart_air_brick_floor_area += *area;
                }
            }
        }
    }

    Ok(SmartAirBrickData {
        control_name: smart_air_brick_control_name,
        vents_open_during_airtightness_test,
        total_smart_air_brick_floor_area,
        total_external_floor_area,
    })
}

#[derive(Clone, Debug)]
struct SmartAirBrickData {
    control_name: Option<ArcStr>,
    vents_open_during_airtightness_test: Option<bool>,
    total_smart_air_brick_floor_area: f64,
    total_external_floor_area: f64,
}

/// A reporter that can be passed into individual models and used to report up obscure/ unlikely errors.
/// This means that a method that would be expected to return without erroring can indicate an error without
/// necessitating passing a result all the way up the call stack, including through methods that one would not
/// expect to be fallible. Should be used sparingly; an exception (get it?) rather than a rule.
///
/// Typical usage at the end of a method:
///
/// ```
/// self.error_reporter.report(err).and_return(f64::default())
/// ```
#[derive(Clone, Debug, Default)]
pub struct ObscureErrorReporter(Arc<Mutex<Option<Box<dyn std::error::Error + Send + Sync>>>>);

impl ObscureErrorReporter {
    pub fn report(
        &self,
        error: impl Into<Box<dyn std::error::Error + Send + Sync + 'static>>,
    ) -> AndReturn {
        let mut lock = self.0.lock();
        lock.replace(error.into());

        AndReturn
    }

    pub(crate) fn found_error(&self) -> Option<Box<dyn std::error::Error + Send + Sync>> {
        self.0.lock().take()
    }
}

/// simple empty struct that provides a pass-through and_return method
pub struct AndReturn;

impl AndReturn {
    pub fn and_return<T>(self, value: T) -> T {
        value
    }
}

/// An error encountered when building the corpus.
#[derive(Debug, Error)]
#[cfg_attr(test, visibility::make(pub(crate)))]
pub enum BuildError {
    #[non_exhaustive]
    #[error(transparent)]
    General(#[from] anyhow::Error),
    #[error("{0}")]
    PreheatedWaterSourceCircularDependency(String),
    #[error("Preheated water sources in the input must reference either a storage tank or a smart hot water tank."
    )]
    PreheatedWaterSourceDidNotReferenceTank,
    #[error("charge_level for control '{name}' has {values_count} value(s) but the simulation requires {required_length} (one per day, plus one). Provide a value for each day, or a single value to apply to all days."
    )]
    InsufficientControlChargeLevelValuesForSimulation {
        name: String,
        required_length: usize,
        values_count: usize,
    },
    #[error("Circular control references detected in combination control involving control with name '{0}'."
    )]
    CircularReferenceDetectedInCombinationControl(String),
    #[error("A reference '{0}' to a control was found that is not defined in the input controls section."
    )]
    BadControlReference(String),
    #[error("A reference '{0}' to a control was found within a combination control input that is not defined in the input controls section."
    )]
    BadControlReferenceForCombinationControl(String),
    #[error("Either a u-value or a thermal resistance construction was expected to be provided for building element '{building_element}'."
    )]
    UValueOrThermalResistanceConstructionNotProvided { building_element: String },
    #[error("Values are missing for the field '{0}' in the external conditions provided.")]
    ExternalConditionsFieldValuesMissing(&'static str),
    #[error("The space heat system(s) '{0}' was referenced by systems in multiple zones.")]
    SpaceHeatSystemReferencedByMultipleZones(String),
    #[error("The space heat system(s) '{0}' was referenced by systems in multiple zones.")]
    SpaceCoolSystemReferencedByMultipleZones(String),
    #[error("Incompatible control provided: {0}")]
    IncompatibleControl(String),
    #[error("Error when building HEM {domain_model} model: {error}")]
    #[allow(clippy::enum_variant_names)]
    DomainModelBuildError {
        domain_model: &'static str,
        #[source]
        error: Box<dyn std::error::Error + Send + Sync>,
    },
    #[error("Incompatible mechanical ventilation for heat pump: {0}")]
    IncompatibleMechanicalVentilationForHeatPump(&'static str),
    #[error("Invalid pipework input: {0}")]
    InvalidPipework(#[from] InvalidPipeworkInput),
    #[error("For a smart hot water tank, the provided heater position must be the same for all heat sources."
    )]
    SmartHotWaterTankNeedsConsistentHeaterPosition,
    #[error("Expected the referenced heat source wet entry '{0}' to be a heat network.")]
    IncompatibleHeatSourceWet(String),
    #[error("A schedule was provided that contained null values: {0}")]
    ExpectedNoNullValuesInSchedule(String),
    #[error("A reference to an energy supply {0} was found that is not in the energy supply input section.")]
    BadEnergySupplyReference(String),
    #[error("A reference to a heat source wet entry '{0}' was found that is not in the heat source wet input section.")]
    BadHeatSourceWetReference(String),
    #[error("A reference to a cold water source entry '{0}' was found that is not in the cold water source input section.")]
    BadColdWaterSourceReference(String),
    #[error("A reference to a zone entry '{0}' was found that is not in the zone input section.")]
    BadZoneReference(String),
    #[error("A battery that can be charged from the grid is present but no tariff data has been made available to this HEM calculation.")]
    TariffDataNotProvided,
    #[error(
        "An opaque building element with a pitch of less than 60° needs to specify whether it is an unheated pitched roof."
    )]
    NotSpecifiedWhetherRoofIsUnheated,
    #[error("An appliance gains input should either have `Events` and `Standby` fields, or a `schedule` field.")]
    InvalidApplianceGainsFieldCombination,
    #[error("A combi boiler cannot use {0} a HeatSourceWet")]
    InvalidHeatSourceWetForCombiBoiler(&'static str),
    #[error("A heat pump with a heat network source must also specify an energy supply for the heat network using the `EnergySupply_heat_network` field.")]
    HeatPumpWithHeatNetworkSourceMissingEnergySupply,
    #[error("A heat pump heat source must also specify a `temp_flow_limit_upper` field.")]
    HeatPumpHeatSourceMissingTempFlowLimitUpperField,
    #[error("Names for heat sources (pre-heated and hot water sources) must be unique within the input: {0} was found in more than one location.")]
    HeatSourceNamesNotUnique(String),
    #[error("An HIU needs a `setpoint_temp` field to be provided.")]
    HiuMissingSetpointTempField,
    #[error("An error that we did not expect to happen, did. We will investigate. Error: {0}")]
    Unexpected(String),
}

impl From<CircularDependencyError> for BuildError {
    fn from(err: CircularDependencyError) -> Self {
        Self::PreheatedWaterSourceCircularDependency(err.to_string())
    }
}

impl From<ExternalConditionsDataMissingError> for BuildError {
    fn from(err: ExternalConditionsDataMissingError) -> Self {
        Self::ExternalConditionsFieldValuesMissing(err.field)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::common::WaterSupply;
    use crate::input::{
        HeatSourceWet as HeatSourceWetInput, HotWaterSourceDetails, Input, SetpointChangeDirection,
        WasteWaterHeatRecoveryDetails,
    };
    use rstest::{fixture, rstest};
    use serde_json::{json, Value};
    use serde_valid::Validate;
    use std::sync::Arc;

    #[fixture]
    fn minimal_input() -> Input {
        const NUM_TIMESTEPS: usize = 8;
        let air_temperatures = [10.; NUM_TIMESTEPS];
        let wind_speeds = [4.; NUM_TIMESTEPS];
        let wind_directions = [180.; NUM_TIMESTEPS];
        let diffuse_horizontal_radiation = [100.; NUM_TIMESTEPS];
        let direct_beam_radiation = [200.; NUM_TIMESTEPS];
        let solar_reflectivity_of_ground = [0.2; NUM_TIMESTEPS];
        let schedule_main = [0.; NUM_TIMESTEPS];
        let temperatures = [10.; NUM_TIMESTEPS];

        serde_json::from_value(json!({
            "temp_internal_air_static_calcs": 20.0,
            "SimulationTime": {
                "start": 0,
                "end": NUM_TIMESTEPS,
                "step": 1,
            },
            "ExternalConditions": {
                "air_temperatures": air_temperatures,
                "wind_speeds": wind_speeds,
                "wind_directions": wind_directions,
                "diffuse_horizontal_radiation": diffuse_horizontal_radiation,
                "direct_beam_radiation": direct_beam_radiation,
                "solar_reflectivity_of_ground": solar_reflectivity_of_ground,
                "latitude": 51.5,
                "longitude": -0.1,
                "direct_beam_conversion_needed": false,
                "shading_segments": [
                    {"start360": 0, "end360": 360},
                ],
            },
            "InternalGains": {
                "total_internal_gains": {
                    "start_day": 0,
                    "time_series_step": 1,
                    "schedule": {
                        "main": schedule_main,
                    },
                }
            },
            "ApplianceGains": {},
            "Zone": {
                "zone1": {
                    "area": 50.0,
                    "volume": 100.0,
                    "temp_setpnt_init": 21.0,
                    "BuildingElement": {
                        "wall1": {
                            "type": "BuildingElementOpaque",
                            "width": 5.0,
                            "height": 2.5,
                            "area": 12.5,
                            "base_height": 0,
                            "orientation360": 0,
                            "pitch": 90,
                            "solar_absorption_coeff": 0.6,
                            "u_value": 0.18,
                            "areal_heat_capacity": 110000,
                            "mass_distribution_class": "IE",
                        }
                    },
                    "ThermalBridging": {},
                }
            },
            "ColdWaterSource": {
                "mains water": {
                    "start_day": 0,
                    "time_series_step": 1,
                    "temperatures": temperatures,
                }
            },
            "EnergySupply": {
                "mains elec": {
                    "fuel": "electricity",
                    "is_export_capable": false,
                }
            },
            "Control": {
                "min_temp": {
                    "type": "SetpointTimeControl",
                    "start_day": 0,
                    "time_series_step": 1,
                    "schedule": {
                        "main": [
                            {
                                "value": 50.0,
                                "repeat": NUM_TIMESTEPS,
                            }
                        ]
                    },
                },
                "setpoint_temp_max": {
                    "type": "SetpointTimeControl",
                    "start_day": 0,
                    "time_series_step": 1,
                    "schedule": {
                        "main": [
                            {
                                "value": 60.0,
                                "repeat": NUM_TIMESTEPS,
                            }
                        ]
                    },
                },
                "min_soc": {
                    "type": "SetpointTimeControl",
                    "start_day": 0,
                    "time_series_step": 1,
                    "schedule": {
                        "main": [
                            {
                                "value": 0.3,
                                "repeat": NUM_TIMESTEPS,
                            }
                        ]
                    },
                },
                "max_soc": {
                    "type": "SetpointTimeControl",
                    "start_day": 0,
                    "time_series_step": 1,
                    "schedule": {
                        "main": [
                            {
                                "value": 1.0,
                                "repeat": NUM_TIMESTEPS,
                            }
                        ]
                    },
                },
            },
            "Events": {
                "Shower": {},
                "Bath": {},
                "Other": {},
            },
            "InfiltrationVentilation": {
                "cross_vent_possible": false,
                "shield_class": "Normal",
                "terrain_class": "OpenField",
                "ventilation_zone_base_height": 2.5,
                "altitude": 30,
                "Vents": {},
                "Leaks": {
                    "ventilation_zone_height": 6,
                    "test_pressure": 50,
                    "test_result": 1.2,
                    "env_area": 220,
                },
            },
            "HotWaterDemand": {
                "Shower": {},
                "Bath": {},
                "Other": {},
                "Distribution": {},
            },
            "HotWaterSource": {},
            "WWHRS": {},
        }))
        .unwrap()
    }

    fn create_preheated_water_source_storage_tank(
        name: &str,
        cold_water_source_name: &str,
    ) -> PreHeatedWaterSourceDetails {
        serde_json::from_value(json!(
        {"type": "StorageTank",
        "volume": 24.0,
        "daily_losses": 1.55,
        "init_temp": 48.0,
        "ColdWaterSource": cold_water_source_name,
        "HeatSource": {
            format!("{name}_immersion"): {
                "type": "ImmersionHeater",
                "power": 3.0,
                "EnergySupply": "mains elec",
                "heater_position": 0.3,
                "thermostat_position": 0.33,
                "Controlmin": "min_temp",
                "Controlmax": "setpoint_temp_max"
            }}
            }))
        .unwrap()
    }

    fn create_preheated_water_source_smart_hot_water_tank(
        name: &str,
        cold_water_source_name: &str,
    ) -> PreHeatedWaterSourceDetails {
        serde_json::from_value(json!(
            {
            "type": "SmartHotWaterTank",
            "volume": 24.0,
            "daily_losses": 1.68,
            "init_temp": 48.0,
            "ColdWaterSource": cold_water_source_name,
            "EnergySupply_pump": "mains elec",
            "power_pump_kW": 5.0,
            "max_flow_rate_pump_l_per_min": 1000.0,
            "temp_usable": 40.0,
            "temp_setpnt_max": "setpoint_temp_max",
            "HeatSource": {
                format!("{name}_immersion"): {
                    "type": "ImmersionHeater",
                    "power": 3.0,
                    "EnergySupply": "mains elec",
                    "Controlmin": "min_soc",
                    "Controlmax": "max_soc",
                    "heater_position": 0.3,
                }
            },
        }))
        .unwrap()
    }

    fn create_wwhrs_instantaneous(cold_water_source_name: &str) -> WasteWaterHeatRecoveryDetails {
        serde_json::from_value(json!({
            "type": "WWHRS_Instantaneous",
            "ColdWaterSource": cold_water_source_name,
            "flow_rates": [5, 7, 9, 11, 13],
            "system_a_efficiencies": [44.8, 39.1, 34.8, 31.4, 28.6],
            "system_a_utilisation_factor": 0.7,
        }))
        .unwrap()
    }

    fn create_point_of_use(cold_water_source_name: &str) -> HotWaterSourceDetails {
        serde_json::from_value(json!({
            "type": "PointOfUse",
            "efficiency": 1.0,
            "EnergySupply": "mains elec",
            "ColdWaterSource": cold_water_source_name,
            "setpoint_temp": 52.0,
        }))
        .unwrap()
    }

    fn build_project(input: Input) -> anyhow::Result<Corpus> {
        input.validate()?;

        Ok(Corpus::from_inputs(
            Arc::new(input),
            None,
            None,
            &OutputOptions::default(),
        )?)
    }

    #[rstest]
    /// A non-tank hot water source (PointOfUse) accepts a WWHRS as its cold feed.
    ///
    /// Cold-feed resolution applies to every hot water source type, so a PointOfUse
    /// may reference a WWHRS in the same way a storage tank can.
    fn test_point_of_use_cold_feed_from_wwhrs() {
        let mut input = minimal_input();
        input.waste_water_heat_recovery.replace(
            [(
                arcstr::literal!("wwhrs1"),
                create_wwhrs_instantaneous("mains water"),
            )]
            .into(),
        );
        input.hot_water_source =
            [(arcstr::literal!("hw_pou"), create_point_of_use("wwhrs1"))].into();

        let corpus = build_project(input).unwrap();

        let Corpus {
            hot_water_sources,
            wwhrs,
            ..
        } = corpus;

        let WaterSupply::Wwhrs(wwhrs_source) = hot_water_sources["hw_pou"].get_cold_water_source()
        else {
            panic!()
        };

        // comparing memory addresses to check the referenced items are the same as getting locks should create a deadlock in the matching case
        assert!(Arc::ptr_eq(&wwhrs_source, &wwhrs["wwhrs1"]));
    }

    #[rstest]
    /// A non-tank hot water source accepts a PreHeatedWaterSource as its cold feed.
    fn test_point_of_use_cold_feed_from_pre_heated_water_source() {
        let mut input = minimal_input();
        input.pre_heated_water_source = [(
            arcstr::literal!("preheat1"),
            create_preheated_water_source_storage_tank("preheat1", "mains water"),
        )]
        .into();
        input.hot_water_source =
            [(arcstr::literal!("hw_pou"), create_point_of_use("preheat1"))].into();

        let corpus = build_project(input).unwrap();

        let hot_water_sources = &corpus.hot_water_sources;
        let HotWaterStorageTank::StorageTank(pre_heated) =
            &corpus.pre_heated_water_sources["preheat1"]
        else {
            panic!()
        };

        let WaterSupply::Preheated(HotWaterStorageTank::StorageTank(hot_water_source)) =
            hot_water_sources["hw_pou"].get_cold_water_source()
        else {
            panic!()
        };

        assert!(Arc::ptr_eq(&hot_water_source, pre_heated));
    }

    #[rstest]
    /// A SmartHotWaterTank is accepted as a PreHeatedWaterSource and built as a tank.
    ///
    /// The pre-heated source path shares the tank handling used for HotWaterSource, so a
    /// smart tank builds identically to a storage tank and can act as another source's
    /// cold feed.
    fn test_smart_hot_water_tank_as_pre_heated_water_source() {
        let mut input = minimal_input();
        input.pre_heated_water_source = [(
            arcstr::literal!("preheat1"),
            create_preheated_water_source_smart_hot_water_tank("preheat1", "mains water"),
        )]
        .into();
        input.hot_water_source =
            [(arcstr::literal!("hw_pou"), create_point_of_use("preheat1"))].into();

        let corpus = build_project(input).unwrap();

        let hot_water_sources = &corpus.hot_water_sources;
        let HotWaterStorageTank::SmartHotWaterTank(pre_heated) =
            &corpus.pre_heated_water_sources["preheat1"]
        else {
            panic!()
        };

        let WaterSupply::Preheated(HotWaterStorageTank::SmartHotWaterTank(hot_water_source)) =
            hot_water_sources["hw_pou"].get_cold_water_source()
        else {
            panic!()
        };

        assert!(Arc::ptr_eq(&hot_water_source, pre_heated));
    }

    #[rstest]
    /// A WWHRS cold feed may supply only one hot water source.
    ///
    /// Allocating it to two hot water sources would double-count its recovered heat.
    fn test_wwhrs_cold_feed_allocated_to_single_hot_water_source() {
        let mut input = minimal_input();
        input.waste_water_heat_recovery.replace(
            [(
                arcstr::literal!("wwhrs1"),
                create_wwhrs_instantaneous("mains water"),
            )]
            .into(),
        );
        input.hot_water_source = [
            (arcstr::literal!("hw_pou_1"), create_point_of_use("wwhrs1")),
            (arcstr::literal!("hw_pou_2"), create_point_of_use("wwhrs1")),
        ]
        .into();

        assert!(build_project(input).is_err());
    }

    #[rstest]
    /// An unrecognised cold water source reference for a PointOfUse is rejected.
    ///
    /// The reference validator covers cold water, pre-heated, and WWHRS sources, so a
    /// name matching none of them fails validation before the project is built.
    fn test_point_of_use_invalid_cold_water_source_rejected() {
        let mut input = minimal_input();
        input.hot_water_source = [(
            arcstr::literal!("hw_pou"),
            create_point_of_use("does not exist"),
        )]
        .into();

        assert!(build_project(input).is_err());
    }

    #[rstest]
    /// Test that PreHeatedWaterSource objects can be initialized in any order.
    fn test_preheated_water_source_initialization_order_independent() {
        let mut input = minimal_input();

        input.pre_heated_water_source = [
            (
                arcstr::literal!("tank1"),
                create_preheated_water_source_storage_tank("tank1", "tank2"),
            ),
            (
                arcstr::literal!("tank2"),
                create_preheated_water_source_storage_tank("tank2", "mains water"),
            ),
        ]
        .into();

        let corpus = build_project(input).unwrap();

        let pre_heated_sources: Vec<ArcStr> =
            corpus.pre_heated_water_sources.keys().cloned().collect();

        assert!(pre_heated_sources.contains(&arcstr::literal!("tank1")));
        assert!(pre_heated_sources.contains(&arcstr::literal!("tank2")));
    }

    ///  Test that circular references between `PreHeatedWaterSource` objects are detected and raise an appropriate error.
    #[rstest]
    fn test_preheated_water_source_circular_reference_detection(mut minimal_input: Input) {
        let tank1 = create_preheated_water_source_storage_tank("tank1", "tank2");
        let tank2 = create_preheated_water_source_storage_tank("tank2", "tank1");

        minimal_input.pre_heated_water_source =
            serde_json::from_value(json!({"tank1": tank1, "tank2": tank2})).unwrap();

        let result = Corpus::from_inputs(
            Arc::new(minimal_input),
            None,
            None,
            &OutputOptions::default(),
        );

        assert!(matches!(
            result.unwrap_err(),
            BuildError::PreheatedWaterSourceCircularDependency(_)
        ));
    }

    /// Test that chains of dependencies work regardless of initialization order
    #[rstest]
    fn test_preheated_water_source_chain_of_dependencies(mut minimal_input: Input) {
        let tank1 = create_preheated_water_source_storage_tank("tank1", "tank2");
        let tank2 = create_preheated_water_source_storage_tank("tank2", "tank3");
        let tank3 = create_preheated_water_source_storage_tank("tank3", "mains water");

        minimal_input.pre_heated_water_source =
            serde_json::from_value(json!({"tank1": tank1, "tank2": tank2, "tank3": tank3}))
                .unwrap();

        let corpus = Corpus::from_inputs(
            Arc::new(minimal_input),
            None,
            None,
            &OutputOptions::default(),
        )
        .unwrap();

        let pre_heated_sources = corpus.pre_heated_water_sources;

        assert!(pre_heated_sources.contains_key("tank1"));
        assert!(pre_heated_sources.contains_key("tank2"));
        assert!(pre_heated_sources.contains_key("tank3"));
    }

    /// Build a minimal manual ChargeControl input dict with the given charge_level.
    fn charge_control_input(charge_level: Value) -> ControlInput {
        serde_json::from_value(json!({"ctrl": {
            "type": "ChargeControl",
            "start_day": 0,
            "time_series_step": 1,
            // 72-hour on schedule; the charge_level length, not the schedule, is under test
            "schedule": {"main": [{"value": true, "repeat": 72}]},
            "charge_level": charge_level,
        }}))
        .unwrap()
    }

    #[rstest]
    /// A charge_level list shorter than the simulation period is rejected.
    ///
    /// A 72-hour simulation needs one value per day plus one (4 values); supplying
    /// fewer is most likely an input error.
    fn test_charge_level_shorter_than_required_raises() {
        // 72 hours -> ceil(72 / 24 + 1) = 4 required values; provide only 2
        let simtime = SimulationTime::new(0., 72., 1.);
        let data = charge_control_input(json!([1.0, 0.5]));

        let result = control_from_input(
            &data,
            Arc::new(external_conditions(simtime.iter())),
            &simtime.iter(),
            &Default::default(),
        );

        assert!(result.is_err());
    }

    // create dummy external conditions
    fn external_conditions(simulation_time_iterator: SimulationTimeIterator) -> ExternalConditions {
        ExternalConditions::new(
            &simulation_time_iterator,
            vec![0.0; 72],
            vec![3.7; 72],
            vec![200.; 72].into_iter().map(|x| x.into()).collect(),
            vec![333.; 72],
            vec![0.; 72],
            vec![0.2; 8760],
            51.42,
            -0.75,
            0,
            0,
            None,
            1.,
            None,
            None,
            false,
            false,
            None,
        )
    }

    #[rstest]
    /// A single charge_level value is broadcast to every day of the simulation period.
    fn test_charge_level_single_value_broadcasts_to_required_length() {
        // 72 hours -> 4 required values; a single value must broadcast to all of them
        let simtime = SimulationTime::new(0., 72., 1.);
        let data = charge_control_input(json!(0.7));

        let control = control_from_input(
            &data,
            Arc::new(external_conditions(simtime.iter())),
            &simtime.iter(),
            &Default::default(),
        )
        .unwrap();

        let Some(Control::Charge(charge_control)) = control.get_with_string("ctrl") else {
            panic!()
        };

        assert_eq!(charge_control.as_ref().charge_level(), vec![Some(0.7); 4]);
    }

    /// Unmet demand counted only where it rises between timesteps.
    mod test_demand_unmet_incremental {
        use crate::corpus::demand_unmet_incremental;

        #[test]
        /// A shortfall held at the same level is counted in the timestep it appears.
        ///
        /// This is what makes the result a lower bound on the energy needed to hold the
        /// setpoint: the two middle timesteps contribute nothing to the incremental unmet
        /// demand, though holding the setpoint would call for energy in each of them.
        fn test_sustained_shortfall_counted_once() {
            assert_eq!(
                demand_unmet_incremental(&[0.0, 2.0, 2.0, 2.0, 0.0]),
                vec![0.0, 2.0, 0.0, 0.0, 0.0]
            );
        }

        #[test]
        /// Where the shortfall grows, only the growth is counted.
        ///
        /// The value before the first timestep is zero, so the first shortfall counts whole.
        fn test_rise_counted_as_the_difference() {
            // 1.5 appears, then rises by 0.5, then by 1.0
            assert_eq!(
                demand_unmet_incremental(&[1.5, 2.0, 3.0]),
                vec![1.5, 0.5, 1.0]
            );
        }

        #[test]
        /// A falling shortfall means the zone is recovering, so nothing is attributable.
        fn test_fall_counted_as_zero() {
            assert_eq!(
                demand_unmet_incremental(&[3.0, 2.0, 0.5]),
                vec![3.0, 0.0, 0.0]
            );
        }

        #[test]
        /// An all-zero series stays all-zero.
        fn test_no_unmet_demand() {
            assert_eq!(
                demand_unmet_incremental(&[0.0, 0.0, 0.0]),
                vec![0.0, 0.0, 0.0]
            );
        }

        #[test]
        /// A run with no timesteps produces no values.
        fn test_empty_series() {
            let empty_vec: Vec<f64> = vec![];
            assert_eq!(demand_unmet_incremental(&[]), empty_vec);
        }

        #[test]
        /// Two shortfalls separated by recovery are counted separately.
        fn test_separate_episodes_each_counted() {
            // 2.0 appears, clears, then 3.0 appears: both are new shortfalls
            assert_eq!(
                demand_unmet_incremental(&[2.0, 0.0, 3.0]),
                vec![2.0, 0.0, 3.0]
            );
        }
    }

    // Setpoint and convective fraction the highest-priority required heating /
    // cooling system would supply; chosen distinct so the test can confirm which
    // system's values reach space_heat_cool_demand.

    // skipping tests for unmet_demand as they use mocks and spies and a disproportionate amount of setup

    #[rstest]
    /// Advanced start anticipates a change in setpoint in the direction the input gives.
    ///
    /// Three controls share a schedule that rises from 18 to 21 degC one timestep in and falls to
    /// 16 degC the next, with two timesteps of advanced start. One anticipates rises, one falls,
    /// and one, giving no direction, anticipates neither.
    fn test_setpoint_change_anticipated_as_input_states() {
        let simulation_time = SimulationTime::new(0., 3., 1.);

        let mut data_control: IndexMap<&'static str, ControlDetails> = Default::default();
        for (name, change) in [
            ("rising", Some(SetpointChangeDirection::Rising)),
            ("falling", Some(SetpointChangeDirection::Falling)),
            ("neither", None),
        ] {
            data_control.insert(
                name,
                serde_json::from_value(json!({
                    "type": "SetpointTimeControl",
                    "start_day": 0,
                    "time_series_step": 1,
                    "advanced_start": 2,
                    "schedule": {"main": [18.0, 21.0, 16.0]},
                    "anticipate_setpoint_change": change,
                }))
                .unwrap(),
            );
        }

        let mut setpnt: IndexMap<&'static str, f64> = Default::default();
        let external_conditions = Arc::new(external_conditions(simulation_time.iter()));

        let simulation_time_iterator = simulation_time.iter();
        let timestep = simulation_time_iterator.current_iteration();

        for (name, data) in data_control {
            let control = single_control_from_details(
                name,
                &data,
                external_conditions.clone(),
                &simulation_time_iterator,
                &Default::default(),
                &ObscureErrorReporter::default(),
            )
            .unwrap();
            let setpoint_time_control = if let Control::SetpointTime(control) = control {
                control
            } else {
                unreachable!()
            };
            setpnt.insert(name, setpoint_time_control.setpnt(timestep).unwrap());
        }

        assert_eq!(
            setpnt,
            IndexMap::from([("rising", 21.0), ("falling", 16.0), ("neither", 18.0)])
        );
    }

    #[fixture]
    /// Extend a minimal project to one that a full run accepts.
    ///
    /// A full run needs a year of weather, and one hot water event and a source to serve it.
    fn extend_for_full_run(minimal_input: Input) -> Input {
        let mut input_json = serde_json::to_value(minimal_input).unwrap();

        for name in [
            "air_temperatures",
            "wind_speeds",
            "wind_directions",
            "diffuse_horizontal_radiation",
            "direct_beam_radiation",
            "solar_reflectivity_of_ground",
        ] {
            let single_value = input_json["ExternalConditions"][name][0].clone();
            input_json
                .get_mut("ExternalConditions")
                .unwrap()
                .as_object_mut()
                .unwrap()
                .insert(
                    name.to_string(),
                    Value::Array(vec![single_value; 8760].into()),
                );
        }

        input_json
            .get_mut("Events")
            .unwrap()
            .as_object_mut()
            .unwrap()
            .insert(
                "Other".to_string(),
                json!({"other": [{"start": 0.0, "duration": 1.0, "temperature": 41.0}]}),
            );
        input_json
            .get_mut("HotWaterDemand")
            .unwrap()
            .as_object_mut()
            .unwrap()
            .insert(
                "Other".to_string(),
                json!({
                    "other": {"flowrate": 8.0, "ColdWaterSource": "mains water"}
                }),
            );
        input_json.as_object_mut().unwrap().insert(
            "HotWaterSource".to_string(),
            json!({"hw cylinder": create_point_of_use("mains water")}),
        );

        serde_json::from_value(input_json).unwrap()
    }

    #[rstest]
    /// A MIN combination whose members require a setpoint at different times is refused.
    ///
    /// The heater follows the lower of a fixed 25 degC control and a 24 degC control that is off
    /// for two timesteps, with two timesteps of advanced start. Through the gap the member that is
    /// off requires nothing while the fixed control requires 25 degC, so the run is refused.
    fn test_combination_with_members_requiring_setpoints_at_different_times_is_refused(
        extend_for_full_run: Input,
    ) {
        let mut input = extend_for_full_run;
        input.control.extra.insert(
            arcstr::literal!("gap"),
            serde_json::from_value(json!({
                "type": "SetpointTimeControl",
                "start_day": 0,
                "time_series_step": 1,
                "advanced_start": 2,
                "schedule": {
                    "main": [
                        {"value": 24.0, "repeat": 2},
                        {"value": null, "repeat": 2},
                        {"value": 24.0, "repeat": 4},
                    ]
                },
            }))
            .unwrap(),
        );
        input.control.extra.insert(
            arcstr::literal!("fixed"),
            serde_json::from_value(json!({
                "type": "SetpointTimeControl",
                "start_day": 0,
                "time_series_step": 1,
                "schedule": {"main": [{"value": 25.0, "repeat": 8}]},
            }))
            .unwrap(),
        );
        input.control.extra.insert(
            arcstr::literal!("combined"),
            serde_json::from_value(json!({
                "type": "CombinationTimeControl",
                "combination": {"main": {"operation": "MIN", "controls": ["gap", "fixed"]}},
            }))
            .unwrap(),
        );

        input.space_heat_system = Some(
            serde_json::from_value(json!(
                {"heater": {
                    "type": "InstantElecHeater",
                    "Control": "combined",
                    "EnergySupply": "mains elec",
                    "frac_convective": 0.4,
                    "rated_power": 0.1,
                }
            }))
            .unwrap(),
        );
        input.zone.get_mut("zone1").unwrap().space_heat_system =
            SystemReference::Single(arcstr::literal!("heater"));

        let corpus = build_project(input).unwrap();

        // check that the run fails (although ideally validation should detect this before the simulation starts!!)
        assert!(corpus.run().is_err());
    }

    fn heat_pump_input() -> HeatSourceWetDetails {
        serde_json::from_value(json!({
            "type": "HeatPump",
            "EnergySupply": "mains elec",
            "source_type": "OutsideAir",
            "sink_type": "Water",
            "backup_ctrl_type": "TopUp",
            "time_delay_backup": 2.0,
            "modulating_control": true,
            "min_modulation_rate_35": 0.35,
            "min_modulation_rate_55": 0.4,
            "time_constant_onoff_operation": 140,
            "temp_return_feed_max": 70.0,
            "temp_lower_operating_limit": -5.0,
            "min_temp_diff_flow_return_for_hp_to_operate": 0.0,
            "var_flow_temp_ctrl_during_test": true,
            "power_heating_circ_pump": 0.015,
            "power_source_circ_pump": 0.01,
            "power_standby": 0.015,
            "power_crankcase_heater": 0.01,
            "power_off": 0.015,
            "power_max_backup": 3.0,
            // Test data at 35 °C and 55 °C design flow, letters A–D plus F, as required
            // by the EN 14825 capacity/CoP interpolation.
            "test_data_EN14825": [
                {
                    "test_letter": "A",
                    "capacity": 8.4,
                    "cop": 4.6,
                    "design_flow_temp": 35,
                    "temp_outlet": 34,
                    "temp_source": 0,
                    "temp_test": -7,
                },
                {
                    "test_letter": "B",
                    "capacity": 8.3,
                    "cop": 4.9,
                    "design_flow_temp": 35,
                    "temp_outlet": 30,
                    "temp_source": 0,
                    "temp_test": 2,
                },
                {
                    "test_letter": "C",
                    "capacity": 8.3,
                    "cop": 5.1,
                    "design_flow_temp": 35,
                    "temp_outlet": 27,
                    "temp_source": 0,
                    "temp_test": 7,
                },
                {
                    "test_letter": "D",
                    "capacity": 8.2,
                    "cop": 5.4,
                    "design_flow_temp": 35,
                    "temp_outlet": 24,
                    "temp_source": 0,
                    "temp_test": 12,
                },
                {
                    "test_letter": "F",
                    "capacity": 8.4,
                    "cop": 4.6,
                    "design_flow_temp": 35,
                    "temp_outlet": 34,
                    "temp_source": 0,
                    "temp_test": -7,
                },
                {
                    "test_letter": "A",
                    "capacity": 8.8,
                    "cop": 3.2,
                    "design_flow_temp": 55,
                    "temp_outlet": 52,
                    "temp_source": 0,
                    "temp_test": -7,
                },
                {
                    "test_letter": "B",
                    "capacity": 8.6,
                    "cop": 3.6,
                    "design_flow_temp": 55,
                    "temp_outlet": 42,
                    "temp_source": 0,
                    "temp_test": 2,
                },
                {
                    "test_letter": "C",
                    "capacity": 8.5,
                    "cop": 3.9,
                    "design_flow_temp": 55,
                    "temp_outlet": 36,
                    "temp_source": 0,
                    "temp_test": 7,
                },
                {
                    "test_letter": "D",
                    "capacity": 8.5,
                    "cop": 4.3,
                    "design_flow_temp": 55,
                    "temp_outlet": 30,
                    "temp_source": 0,
                    "temp_test": 12,
                },
                {
                    "test_letter": "F",
                    "capacity": 8.8,
                    "cop": 3.2,
                    "design_flow_temp": 55,
                    "temp_outlet": 52,
                    "temp_source": 0,
                    "temp_test": -7,
                },
            ],
        }))
        .unwrap()
    }

    /// PCM heat battery charged by heat pump "hp" plus a direct electric backup.
    ///
    /// The two charging sources are given non-overlapping RangeTimeControl schedules
    /// (the heat pump for the first half of the run, the electric backup for the
    /// second) as the battery requires; only the wet source creates a hydronic
    /// charging connection.
    fn pcm_battery_hydronic_charging_dict() -> HeatSourceWetInput {
        let heat_battery = serde_json::from_value(json!({
            "type": "HeatBattery",
            "battery_type": "pcm",
            "EnergySupply": "mains elec",
            "electricity_circ_pump": 0.06,
            "electricity_standby": 0.0244,
            "max_rated_losses": 0.1,
            "number_of_units": 1,
            "temp_init": 20,
            "simultaneous_charging_and_discharging": false,
            "heat_storage_kJ_per_K_above_Phase_transition": 381.5,
            "heat_storage_kJ_per_K_below_Phase_transition": 305.2,
            "heat_storage_kJ_per_K_during_Phase_transition": 12317,
            "phase_transition_temperature_upper": 59,
            "phase_transition_temperature_lower": 57,
            "max_temperature": 80,
            "velocity_in_HEX_tube_at_1_l_per_min_m_per_s": 0.035,
            "inlet_diameter_mm": 6.5,
            "A": 174.33952,
            "B": -931.565,
            "flow_rate_l_per_min": 10,
            "temp_min_useful": 10.0,
            "HeatSource": {
                "hp_source": {
                    "type": "HeatSourceWet",
                    "name": "hp",
                    "temp_flow_limit_upper": 65.0,
                    "flow_rate_charging_l_per_min": 10.0,
                    "A": 174.33952,
                    "B": -931.565,
                    "velocity_in_HEX_tube_at_1_l_per_min_m_per_s": 0.035,
                    "inlet_diameter_mm": 6.5,
                    "Control": "hp_charge_control",
                },
                "electric_backup": {
                    "type": "DirectElectric",
                    "rated_charge_power": 20.0,
                    "Control": "elec_charge_control",
                },
            },
        }))
        .unwrap();

        [
            (arcstr::literal!("hb1"), heat_battery),
            (arcstr::literal!("hp"), heat_pump_input()),
        ]
        .into()
    }

    fn range_time_control(lower_schedule: Value, upper_schedule: Value) -> ControlDetails {
        serde_json::from_value(json!({
            "type": "RangeTimeControl",
            "start_day": 0,
            "time_series_step": 1,
            "schedule_lower": {"main": lower_schedule},
            "schedule_upper": {"main": upper_schedule},
        }))
        .unwrap()
    }

    #[rstest]
    /// A wet charging source's energy connection is folded into the battery's CoP input.
    ///
    /// A heat battery charged by a wet heat source records the energy that source consumes
    /// on a dedicated charging connection ("<source>_pcm_charging: <battery>"), separate
    /// from the battery's own connection. That connection must be registered against the
    /// battery so its energy is apportioned into the CoP denominator of every service the
    /// battery supplies; otherwise the denominator omits the charging energy and the CoP is
    /// implausibly high. The direct electric backup, being on the battery's own
    /// connection, adds no separate charging connection.
    fn test_hydronic_charging_connection_registered_against_battery() {
        let mut input = minimal_input();

        // Non-overlapping charging windows: heat pump first half, electric backup second.
        input.control.extra.insert(
            arcstr::literal!("hp_charge_control"),
            range_time_control(
                json!([{"value": 0.3, "repeat": 4}, {"value": null, "repeat": 4}]),
                json!([{"value": 0.9, "repeat": 4}, {"value": null, "repeat": 4}]),
            ),
        );
        input.control.extra.insert(
            arcstr::literal!("elec_charge_control"),
            range_time_control(
                json!([{"value": null, "repeat": 4}, {"value": 0.2, "repeat": 4}]),
                json!([{"value": null, "repeat": 4}, {"value": 0.95, "repeat": 4}]),
            ),
        );
        input
            .heat_source_wet
            .replace(pcm_battery_hydronic_charging_dict());

        let corpus = build_project(input).unwrap();

        let charging_conns = &corpus.charging_connection_names_for_heat_battery["hb1"];
        assert_eq!(
            charging_conns.iter().map(|x| x.as_str()).collect_vec(),
            vec!["hb1", "hp_pcm_charging: hb1"]
        );
    }
}
