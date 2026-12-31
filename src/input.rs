use crate::core::external_conditions::{ShadingSegment, WindowShading};
use crate::core::heating_systems::heat_pump::TestLetter;
use crate::core::schedule::{BooleanSchedule, NumericSchedule};
use crate::core::simulation_time::SimulationTime;
use crate::core::units::{calculate_thermal_resistance_of_virtual_layer, Orientation360};
use crate::read_weather_file::ExternalConditions as ExternalConditionsFromFile;
use crate::HEM_VERSION;
use anyhow::{anyhow, bail};
use approx::relative_eq;
#[cfg(feature = "fuzzing")]
use arbitrary::Arbitrary;
use arcstr::ArcStr;
use educe::Educe;
use indexmap::{IndexMap, IndexSet};
use itertools::Itertools;
use monostate::MustBe;
use ordered_float::OrderedFloat;
use parking_lot::Mutex;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use serde_aux::field_attributes::deserialize_default_from_empty_object;
use serde_enum_str::{Deserialize_enum_str, Serialize_enum_str};
use serde_json::{json, Map, Value as JsonValue};
use serde_repr::{Deserialize_repr, Serialize_repr};
use serde_valid::validation::error::{Format, Message};
use serde_valid::validation::{Error, ObjectErrors, PropertyErrorsMap, VecErrors};
use serde_valid::{MinimumError, Validate};
use serde_with::{serde_as, skip_serializing_none, DefaultOnNull};
use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::{Debug, Display, Formatter};
use std::hash::Hash;
use std::ops::Index;
use std::sync::Arc;

const HOURS_IN_YEAR: usize = 8760;

#[serde_as]
#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(test, derive(PartialEq))]
#[serde(rename_all = "PascalCase", deny_unknown_fields)]
#[validate(custom = validate_shower_waste_water_heat_recovery_systems)]
#[validate(custom = validate_exhaust_air_heat_pump_ventilation_compatibility)]
#[validate(custom = validate_heat_pump_services_temp_flow_limit_upper)]
#[validate(custom = validate_time_series)]
#[validate(custom = validate_smart_appliance_control_names)]
#[validate(custom = validate_zone_processing_order)]
#[validate(custom = validate_energy_supply_fuel_compatibility)]
#[validate(custom = validate_tariff_data_time_series_step)]
pub struct Input {
    /// Metadata for the input file
    #[serde(rename = "metadata")]
    #[validate]
    metadata: Option<InputMetadata>,

    #[serde(default)]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) appliance_gains: ApplianceGains,

    #[validate(custom = validate_map)]
    pub(crate) cold_water_source: ColdWaterSourceInput,

    #[validate(custom = validate_map)]
    pub(crate) control: Control,

    #[validate(custom = validate_map)]
    pub(crate) energy_supply: EnergySupplyInput,

    #[serde(rename = "Events")]
    #[validate]
    pub(crate) water_heating_events: WaterHeatingEvents,

    #[validate]
    pub(crate) external_conditions: Arc<ExternalConditionsInput>,

    /// Dictionary of available wet heat sources, keyed by user-defined names (e.g., 'boiler', 'hp', 'HeatNetwork', 'hb1'). Other models reference these keys via their heat_source_wet fields.
    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) heat_source_wet: HeatSourceWet,

    #[validate]
    pub(crate) hot_water_demand: HotWaterDemand,

    #[validate(custom = validate_map)]
    pub(crate) hot_water_source: HotWaterSource,

    #[validate]
    pub(crate) infiltration_ventilation: InfiltrationVentilation,

    #[validate]
    pub(crate) internal_gains: InternalGains,

    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) on_site_generation: OnSiteGeneration,

    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) pre_heated_water_source: IndexMap<ArcStr, PreHeatedWaterSourceDetails>,

    #[validate]
    pub simulation_time: SimulationTime,

    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    #[validate(custom = validate_map)]
    pub(crate) smart_appliance_controls: IndexMap<ArcStr, SmartApplianceControlDetails>,

    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) space_cool_system: SpaceCoolSystem,

    #[serde(default, skip_serializing_if = "IndexMap::is_empty")]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) space_heat_system: SpaceHeatSystem,

    #[validate]
    pub(crate) tariff_data: Option<TariffDataInput>,

    #[serde(rename = "temp_internal_air_static_calcs")]
    pub(crate) temp_internal_air_static_calcs: f64,

    #[serde(default, rename = "WWHRS", skip_serializing_if = "IndexMap::is_empty")]
    #[serde_as(as = "DefaultOnNull")]
    #[validate(custom = validate_map)]
    pub(crate) waste_water_heat_recovery: WasteWaterHeatRecovery,

    #[validate(custom = validate_map)]
    pub(crate) zone: ZoneDictionary,

    /// Order in which zones are served by their heating and cooling systems. Required
    /// when more than one zone is heated or cooled, so that the order in which zones
    /// draw on a shared source is an explicit choice rather than a consequence of the
    /// order zones appear in the input. Lists every zone name exactly once.
    pub(crate) zone_processing_order: Option<IndexSet<ArcStr>>,
}

impl Input {
    pub fn space_heat_system(&self) -> &SpaceHeatSystem {
        &self.space_heat_system
    }

    pub fn hot_water_source(&self) -> &HotWaterSource {
        &self.hot_water_source
    }

    pub fn energy_supply(&self) -> &EnergySupplyInput {
        &self.energy_supply
    }

    pub fn total_floor_area(&self) -> f64 {
        self.zone.values().map(|z| z.area).sum::<f64>()
    }

    pub fn heat_source_wet(&self) -> &HeatSourceWet {
        &self.heat_source_wet
    }
}

#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) struct InputMetadata {
    #[validate(custom = validate_hem_core_version)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::current_hem_version))]
    hem_core_version: ArcStr,
}

fn validate_map<T, U, V>(map: &V) -> Result<(), serde_valid::validation::Error>
where
    T: Eq + Hash + AsRef<str>,
    U: Validate,
    for<'a> &'a V: IntoIterator<Item = (&'a T, &'a U)>,
{
    let mut properties = PropertyErrorsMap::new();

    for (key, value) in map {
        if let Err(errors) = value.validate() {
            properties.insert(Cow::Owned(key.as_ref().to_owned()), errors);
        }
    }

    if properties.is_empty() {
        Ok(())
    } else {
        Err(Error::Properties(ObjectErrors::new(
            VecErrors::new(),
            properties,
        )))
    }
}

fn validate_optional_map<T, U, V>(map: &Option<V>) -> Result<(), serde_valid::validation::Error>
where
    T: Eq + Hash + AsRef<str>,
    U: Validate,
    for<'a> &'a V: IntoIterator<Item = (&'a T, &'a U)>,
{
    match map {
        Some(map) => validate_map(map),
        None => Ok(()),
    }
}

fn validate_hem_core_version(hem_core_version: &str) -> Result<(), serde_valid::validation::Error> {
    (hem_core_version == HEM_VERSION)
        .then_some(())
        .ok_or_else(|| serde_valid::validation::Error::Custom(
            format!("hem_core_version was expected to be '{HEM_VERSION}' but was provided as '{hem_core_version}'")
        ))
}

fn validate_shower_waste_water_heat_recovery_systems(
    input: &Input,
) -> Result<(), serde_valid::validation::Error> {
    for (shower_name, shower) in input.hot_water_demand.shower.0.iter() {
        if let Shower::MixerShower {
            wwhrs_config:
                Some(MixerShowerWwhrsConfiguration {
                    waste_water_heat_recovery_system: wwhrs,
                    ..
                }),
            ..
        } = shower
        {
            if !input.waste_water_heat_recovery.contains_key(wwhrs.as_str()) {
                return custom_validation_error(
                    format!("WWHRS value '{wwhrs}' not found in Input.WWHRS (from Input.HotWaterDemand.Shower['{shower_name}'].WWHRS)")
                );
            }
        }
    }

    Ok(())
}

/// Validate that exhaust air heat pumps are compatible with ventilation systems.
fn validate_exhaust_air_heat_pump_ventilation_compatibility(
    input: &Input,
) -> Result<(), serde_valid::validation::Error> {
    fn vent_is_incompatible(vent: &MechVentData) -> bool {
        matches!(
            vent,
            MechVentData::IntermittentMev { .. } | MechVentData::DecentralisedContinuousMev { .. }
        )
    }

    let exhaust_air_source_types = [
        HeatPumpSourceType::ExhaustAirMEV,
        HeatPumpSourceType::ExhaustAirMVHR,
        HeatPumpSourceType::ExhaustAirMixed,
    ];

    let exhaust_air_heat_pumps: IndexMap<ArcStr, HeatPumpSourceType> = input
        .heat_source_wet
        .iter()
        .filter_map(|(name, source)| {
            if let HeatSourceWetDetails::HeatPump { source_type, .. } = source {
                if exhaust_air_source_types.contains(source_type) {
                    Some((name.into(), *source_type))
                } else {
                    None
                }
            } else {
                None
            }
        })
        .collect();

    if exhaust_air_heat_pumps.is_empty() {
        return Ok(());
    }

    let incompatible_vents: IndexMap<ArcStr, &'static str> = input
        .infiltration_ventilation
        .mechanical_ventilation
        .iter()
        .filter_map(|(vent_name, vent_data)| {
            vent_is_incompatible(&vent_data.vent_data)
                .then_some((vent_name.into(), vent_data.vent_data.vent_type()))
        })
        .collect();

    if !incompatible_vents.is_empty() {
        let mut incompatibilities: Vec<ArcStr> = Default::default();
        for (vent_name, vent_type) in incompatible_vents.iter() {
            for (heat_source_name, _heat_source_type) in exhaust_air_heat_pumps.iter() {
                incompatibilities
                        .push(format!("Exhaust air heat pump '{heat_source_name}' is incompatible with ventilation system '{vent_name}' (vent type: {vent_type})").into());
            }
        }

        return custom_validation_error(
                format!(
                    "System incompatibilities found: {}. Exhaust air heat pumps do not work with Intermittent MEV or Decentralised continuous MEV.",
                    incompatibilities.join("; ")
                )
            );
    }

    Ok(())
}

/// Require an upper flow temperature limit on every service a heat pump provides.
///
/// A heat pump needs the upper flow temperature limit to determine its capacity and
/// efficiency for both hot water and wet distribution space heating, but the field is
/// optional on those services because other heat source types do not use it. Rejecting
/// its omission here gives an error naming the service, rather than a failure partway
/// through building the project. All omissions are reported together.
fn validate_heat_pump_services_temp_flow_limit_upper(
    input: &Input,
) -> Result<(), serde_valid::validation::Error> {
    let heat_pump_names: Vec<ArcStr> = input
        .heat_source_wet
        .iter()
        .flat_map(|(name, heat_source)| {
            matches!(heat_source, HeatSourceWetDetails::HeatPump { .. }).then_some(name.clone())
        })
        .collect();

    if heat_pump_names.is_empty() {
        return Ok(());
    }

    let mut omissions: Vec<ArcStr> = Default::default();

    let mut tanks: Vec<(ArcStr, ArcStr, IndexMap<ArcStr, HotWaterHeatSource>)> = input
        .hot_water_source
        .iter()
        .flat_map(|(tank_name, tank)| match tank {
            HotWaterSourceDetails::StorageTank {
                details: StorageTankDetails { heat_source, .. },
            }
            | HotWaterSourceDetails::SmartHotWaterTank {
                details: SmartHotWaterTankDetails { heat_source, .. },
            } => Some((
                arcstr::literal!("HotWaterSource"),
                tank_name.clone(),
                heat_source.clone(),
            )),
            _ => None,
        })
        .collect();
    tanks.extend(
        input
            .pre_heated_water_source
            .iter()
            .map(|(tank_name, tank)| {
                (
                    arcstr::literal!("PreHeatedWaterSource"),
                    tank_name.clone(),
                    tank.heat_source().clone(),
                )
            }),
    );

    for (container, tank_name, heat_sources) in tanks {
        for (heat_source_name, heat_source) in heat_sources {
            if let HotWaterHeatSource::ServiceWaterRegular {
                name,
                temp_flow_limit_upper: None,
                ..
            } = &heat_source
            {
                if heat_pump_names.contains(name) {
                    omissions.push(arcstr::format!("{container}['{tank_name}'].HeatSource['{heat_source_name}'] (heat pump '{name}')"));
                }
            }
        }
    }

    for (system_name, system) in input.space_heat_system.iter() {
        if let SpaceHeatSystemDetails::WetDistribution {
            heat_source:
                SpaceHeatSystemHeatSource {
                    name,
                    temp_flow_limit_upper: None,
                },
            ..
        } = system
        {
            if heat_pump_names.contains(name) {
                omissions.push(arcstr::format!(
                    "SpaceHeatSystem['{system_name}'].HeatSource (heat pump '{name}')"
                ));
            }
        }
    }

    if !omissions.is_empty() {
        return custom_validation_error(
            format!(
                "temp_flow_limit_upper is required where the heat source is a heat pump, but is missing from: {}",
                omissions.join("; ")
            ),
        );
    }

    Ok(())
}

fn validate_time_series(input: &Input) -> Result<(), serde_valid::validation::Error> {
    let Input {
        cold_water_source,
        simulation_time,
        ..
    } = input;

    for cold_water_source in cold_water_source.values() {
        let total_steps = (simulation_time.end_time() - simulation_time.start_time()).ceil()
            / cold_water_source.time_series_step;
        if (cold_water_source.temperatures.len() as f64) < total_steps {
            return custom_validation_error("ColdWaterSource.temperatures does not contain enough values to cover the simulation.");
        }
    }

    Ok(())
}

fn validate_smart_appliance_control_names(
    input: &Input,
) -> Result<(), serde_valid::validation::Error> {
    let appliance_gains_load_shifting_control_names: Vec<ArcStr> = input
        .appliance_gains
        .iter()
        .filter_map(|(_, gains)| {
            gains
                .load_shifting
                .as_ref()
                .and_then(|ls| ls.control.clone())
        })
        .collect();

    for control_name in appliance_gains_load_shifting_control_names {
        if !input
            .smart_appliance_controls
            .contains_key(control_name.as_str())
        {
            return custom_validation_error(
                format!("Provided appliance gains loadshifting control name '{control_name}' does not exist in Input.SmartApplianceControls")
            );
        }
    }

    Ok(())
}

///  Require an explicit zone processing order when more than one zone is heated or cooled.
///
///  When more than one zone has a heating (or cooling) system, the order in which the zones
///  are served can change results if they draw on a shared source that cannot meet their
///  combined demand within a timestep. That order must be a declared input rather than an
///  artefact of the order in which zones appear in the input, so results do not change when
///  zones are reordered or renamed. With at most one heated zone and at most one cooled zone
///  there is no such order to declare, so the field may be omitted.
fn validate_zone_processing_order(input: &Input) -> Result<(), serde_valid::validation::Error> {
    let zone_names = input.zone.keys().cloned().collect::<IndexSet<_>>();

    // A declared order, if present, must be a permutation of the zones.
    if let Some(declared) = input.zone_processing_order.as_ref() {
        let unknown = declared.difference(&zone_names);
        if unknown.clone().count() > 0 {
            return custom_validation_error(format!(
                "ZoneProcessingOrder references zones that do not exist: {}",
                unknown.sorted().join(", "),
            ));
        }
        let missing = zone_names.difference(declared);
        if missing.clone().count() > 0 {
            return custom_validation_error(format!(
                "ZoneProcessingOrder must list every zone exactly once; these zones are missing: {}",
                missing.sorted().join(", "),
            ));
        }
    } else {
        let heated_zones = input
            .zone
            .iter()
            .filter_map(|(name, zone)| (!zone.space_heat_system.is_none()).then_some(name))
            .collect::<BTreeSet<_>>();
        let cooled_zones = input
            .zone
            .iter()
            .filter_map(|(name, zone)| (!zone.space_cool_system.is_none()).then_some(name))
            .collect::<BTreeSet<_>>();

        if heated_zones.len() > 1 || cooled_zones.len() > 1 {
            return custom_validation_error(format!(
                "ZoneProcessingOrder is required when more than one zone is heated or cooled, so the order in which the zones are served is explicit and not dependent on input ordering (heated zones: {}; cooled zones: {})",
                heated_zones.iter().join(", "),
                cooled_zones.iter().join(", "),
            ));
        }
    }

    Ok(())
}

/// Validate each system references an EnergySupply of a compatible fuel.
///
/// Walks every input model that references an EnergySupply by name, looks up
/// the referenced supply's fuel, and checks it against the set of fuels that
/// make physical sense for that system (e.g. heat pumps need electricity,
/// combustion boilers need a combustible fuel, electric auxiliaries always
/// need electricity). HeatSourceWetHIU (district-heat interface) and
/// HeatSourceWetHeatPump's optional heat_network supply are both constrained
/// to FuelType.CUSTOM because no built-in fuel enum member represents
/// district heat; those imported-heat supplies are treated as opaque
/// user-defined fuels. ApplianceGains (hobs and ovens may be gas-fuelled)
/// and HotWaterSourceCombiBoiler / HotWaterSourceHUI /
/// HotWaterSourceHeatBattery (which reference a HeatSourceWet by name and
/// inherit its fuel constraint from the heat_source_wet walk) are skipped.
/// Missing references are left to validate_cross_references to surface.
/// All mismatches are gathered and raised as a single IncompatibleSystemError
/// so the user sees them together.
fn validate_energy_supply_fuel_compatibility(
    input: &Input,
) -> Result<(), serde_valid::validation::Error> {
    let errors = {
        let mut errors: Vec<String> = Vec::new();

        let check = Mutex::new(
            |container: &str,
             key: &[&str],
             class_name: &str,
             field_alias: &str,
             supply_name: &str,
             allowed: &[FuelType],
             allowed_categories: &[FuelCategory]|
             -> Result<(), serde_valid::validation::Error> {
                let supply = input.energy_supply.get(supply_name).ok_or_else(|| {
                    custom_validation_error(format!(
                        "Reference found to undeclared energy supply '{}'",
                        supply_name
                    ))
                });
                let supply = match supply {
                    Ok(supply) => supply,
                    Err(e) => return e,
                };
                let fuel_type = supply.fuel;
                let fuel_category = fuel_type.category();
                if !allowed.contains(&fuel_type) && !allowed_categories.contains(&fuel_category) {
                    let allowed_values: BTreeSet<String> =
                        allowed.iter().map(|fuel| fuel.to_string()).collect();
                    let allowed_category_values: BTreeSet<String> = allowed_categories
                        .iter()
                        .map(|category| category.to_string())
                        .collect();
                    errors.push(format!(
                        "{container}['{}'] ({class_name}.{field_alias}) EnergySupply '{supply_name}' has fuel '{}' but {class_name} requires one of {} or a fuel in one of the categories {}.",
                        key.join(""),
                        supply.fuel,
                        allowed_values.iter().join(", "),
                        allowed_category_values.iter().join(", "),
                    ));
                }

                Ok(())
            },
        );

        let check_tank_heat_sources = |container: &str,
                                       tank_key: &str,
                                       heat_sources: &IndexMap<ArcStr, HotWaterHeatSource>|
         -> Result<(), serde_valid::validation::Error> {
            for (hs_key, hs) in heat_sources {
                let path_key = &[tank_key, ".HeatSource.", hs_key];
                let mut check = check.lock();
                match hs {
                    HotWaterHeatSource::ImmersionHeater { energy_supply, .. } => check(
                        container,
                        path_key,
                        "ImmersionHeater",
                        "EnergySupply",
                        energy_supply,
                        &ELECTRIC_FUELS,
                        &[],
                    )?,
                    HotWaterHeatSource::SolarThermalSystem { energy_supply, .. } => check(
                        container,
                        path_key,
                        "SolarThermalSystem",
                        "EnergySupply",
                        energy_supply,
                        &ELECTRIC_FUELS,
                        &[],
                    )?,
                    HotWaterHeatSource::HeatPumpHotWaterOnly { energy_supply, .. } => check(
                        container,
                        path_key,
                        "HeatPumpHotWaterOnly",
                        "EnergySupply",
                        energy_supply,
                        &ELECTRIC_FUELS,
                        &[],
                    )?,
                    // HeatSourceWetServiceWaterRegular references a HeatSourceWet by
                    // name; its fuel is checked via the heat_source_wet walk below.
                    _ => {}
                }
            }

            Ok(())
        };

        {
            let mut check = check.lock();

            for (key, hs) in input.heat_source_wet.iter() {
                match hs {
                    HeatSourceWetDetails::HeatPump {
                        energy_supply,
                        energy_supply_heat_network,
                        boiler,
                        ..
                    } => {
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceWetHeatPump",
                            "EnergySupply",
                            energy_supply,
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                        if let Some(energy_supply_heat_network) =
                            energy_supply_heat_network.as_ref()
                        {
                            // The heat-network supply feeds imported heat from a
                            // district-heat network. Same reasoning as HeatSourceWetHIU:
                            // no built-in FuelType represents district heat, so it
                            // must be declared as CUSTOM.
                            check(
                                "HeatSourceWet",
                                &[key],
                                "HeatSourceWetHeatPump",
                                "EnergySupply_heat_network",
                                energy_supply_heat_network,
                                &[FuelType::Custom],
                                &[],
                            )?;
                        }

                        if let Some(boiler) = boiler.as_ref() {
                            check(
                                "HeatSourceWet",
                                &[key, ".boiler"],
                                "HeatPumpBoiler",
                                "EnergySupply",
                                boiler.energy_supply.as_str(),
                                &[FuelType::Custom],
                                &[FuelCategory::Gaseous, FuelCategory::Liquid],
                            )?;
                            check(
                                "HeatSourceWet",
                                &[key, ".boiler"],
                                "HeatPumpBoiler",
                                "EnergySupply_aux",
                                boiler.energy_supply_aux.as_str(),
                                &ELECTRIC_FUELS,
                                &[],
                            )?;
                        }
                    }
                    HeatSourceWetDetails::Boiler {
                        energy_supply,
                        energy_supply_aux,
                        ..
                    } => {
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceWetBoiler",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &[FuelType::Custom],
                            &[FuelCategory::Gaseous, FuelCategory::Liquid],
                        )?;
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceWetBoiler",
                            "EnergySupply_aux",
                            energy_supply_aux.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    HeatSourceWetDetails::HeatBattery {
                        battery: HeatBattery::Pcm { energy_supply, .. },
                    } => {
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceWetHeatBatteryPCM",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    HeatSourceWetDetails::HeatBattery {
                        battery: HeatBattery::DryCore { energy_supply, .. },
                    } => {
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceWetHeatBatteryDryCore",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    HeatSourceWetDetails::DirectElectricBoiler { energy_supply, .. } => {
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceDirectElectricBoiler",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    HeatSourceWetDetails::Hiu { energy_supply, .. } => {
                        // The HIU supply represents imported heat from a district-heat
                        // network. There is no built-in FuelType for district heat, so
                        // users must declare it as FuelType.CUSTOM; that category also
                        // makes the user responsible for the supply's physical
                        // properties (emissions factors, primary energy, etc.).
                        check(
                            "HeatSourceWet",
                            &[key],
                            "HeatSourceWetHIU",
                            "EnergySupply",
                            energy_supply,
                            &[FuelType::Custom],
                            &[],
                        )?;
                    }
                }
            }
        }

        for (tank_key, hw) in input.hot_water_source.iter() {
            match hw {
                HotWaterSourceDetails::StorageTank {
                    details: StorageTankDetails { heat_source, .. },
                } => check_tank_heat_sources("HotWaterSource", tank_key, heat_source)?,
                HotWaterSourceDetails::SmartHotWaterTank {
                    details:
                        SmartHotWaterTankDetails {
                            heat_source,
                            energy_supply_pump,
                            ..
                        },
                } => {
                    check.lock()(
                        "HotWaterSource",
                        &[tank_key],
                        "HotWaterSourceSmartHotWaterTank",
                        "EnergySupply_pump",
                        energy_supply_pump,
                        &ELECTRIC_FUELS,
                        &[],
                    )?;
                    check_tank_heat_sources("HotWaterSource", tank_key, heat_source)?;
                }
                HotWaterSourceDetails::PointOfUse { energy_supply, .. } => {
                    // The PointOfUse model uses an efficiency of 1.0 and has
                    // no combustion-specific behaviour (no flue losses, part-load
                    // curve or standby losses), so it can only faithfully represent
                    // an electric point-of-use heater. Widen this constraint if and
                    // when a combustion variant is introduced.
                    check.lock()(
                        "HotWaterSource",
                        &[tank_key],
                        "HotWaterSourcePointOfUse",
                        "EnergySupply",
                        energy_supply.as_str(),
                        &ELECTRIC_FUELS,
                        &[],
                    )?;
                }
                HotWaterSourceDetails::CombiBoiler { .. }
                | HotWaterSourceDetails::Hiu { .. }
                | HotWaterSourceDetails::HeatBattery { .. } => {
                    // HotWaterSourceCombiBoiler, HotWaterSourceHUI and
                    // HotWaterSourceHeatBattery reference a HeatSourceWet by name; their
                    // fuel is checked in the heat_source_wet walk.
                }
            }
        }

        for (tank_key, tank) in input.pre_heated_water_source.iter() {
            check_tank_heat_sources("PreHeatedWaterSource", tank_key, tank.heat_source())?;
        }

        {
            let mut check = check.lock();

            for (key, sh) in input.space_heat_system.iter() {
                match sh {
                    SpaceHeatSystemDetails::InstantElectricHeater { energy_supply, .. } => {
                        check(
                            "SpaceHeatSystem",
                            &[key],
                            "SpaceHeatSystemInstantElectricHeater",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    SpaceHeatSystemDetails::ElectricStorageHeater { energy_supply, .. } => {
                        check(
                            "SpaceHeatSystem",
                            &[key],
                            "SpaceHeatSystemElectricStorageHeater",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    SpaceHeatSystemDetails::WetDistribution { energy_supply, .. } => {
                        if let Some(energy_supply) = energy_supply {
                            check(
                                "SpaceHeatSystem",
                                &[key],
                                "SpaceHeatSystemWetDistribution",
                                "EnergySupply",
                                energy_supply.as_str(),
                                &ELECTRIC_FUELS,
                                &[],
                            )?;
                        }
                    }
                    SpaceHeatSystemDetails::DryElectricUnderfloorHeater {
                        energy_supply, ..
                    } => {
                        check(
                            "SpaceHeatSystem",
                            &[key],
                            "SpaceHeatDryElectricUnderfloorHeater",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    SpaceHeatSystemDetails::WarmAir { .. } => {
                        // SpaceHeatSystemWarmAir references a HeatSourceWet via HeatSource.
                    }
                }
            }

            for (key, sc) in input.space_cool_system.iter() {
                match sc {
                    SpaceCoolSystemDetails::AirConditioning { energy_supply, .. } => {
                        check(
                            "SpaceCoolSystem",
                            &[key],
                            "SpaceCoolSystemAirConditioning",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                }
            }

            // ApplianceGains is intentionally unconstrained: household appliances (hobs,
            // ovens, etc.) can be electric or gas, and gains_fraction already captures
            // the share of the consumed fuel that ends up as heat in the zone.

            for (key, osg) in input.on_site_generation.iter() {
                match osg {
                    PhotovoltaicInputs::WithPanels(PhotovoltaicSystemWithPanels {
                        energy_supply,
                        ..
                    }) => {
                        check(
                            "OnSiteGeneration",
                            &[key],
                            "PhotovoltaicSystemWithPanels",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                    PhotovoltaicInputs::DeprecatedStyle(PhotovoltaicSystem {
                        energy_supply,
                        ..
                    }) => {
                        check(
                            "OnSiteGeneration",
                            &[key],
                            "PhotovoltaicSystem",
                            "EnergySupply",
                            energy_supply.as_str(),
                            &ELECTRIC_FUELS,
                            &[],
                        )?;
                    }
                }
            }

            for (key, mv) in input.infiltration_ventilation.mechanical_ventilation.iter() {
                check(
                    "InfiltrationVentilation.MechanicalVentilation",
                    &[key],
                    "MechanicalVentilation",
                    "EnergySupply",
                    mv.energy_supply.as_str(),
                    &ELECTRIC_FUELS,
                    &[],
                )?;
            }

            for (key, shower) in input.hot_water_demand.shower.0.iter() {
                if let Shower::InstantElectricShower { energy_supply, .. } = shower {
                    check(
                        "HotWaterDemand.Shower",
                        &[key],
                        "ShowerInstantElectric",
                        "EnergySupply",
                        energy_supply.as_str(),
                        &ELECTRIC_FUELS,
                        &[],
                    )?;
                }
            }
        }

        errors
    };

    if !errors.is_empty() {
        return custom_validation_error(format!(
            "Incompatible EnergySupply fuel types found:\n{}",
            errors.join("\n"),
        ));
    }

    Ok(())
}

fn validate_tariff_data_time_series_step(
    input: &Input,
) -> Result<(), serde_valid::validation::Error> {
    if let Some(tariff_data) = input.tariff_data.as_ref() {
        if tariff_data.time_series_step < input.simulation_time.step {
            return custom_validation_error(
                "Tariff data cannot have a smaller step than the simulation",
            );
        }
    }

    Ok(())
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, Eq, Hash, PartialEq, Serialize_enum_str)]
#[serde(rename_all = "snake_case")]
pub(crate) enum FuelCategory {
    Gaseous,
    Liquid,
    Other,
    Virtual,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct ExternalConditionsInput {
    /// List of external air temperatures, one entry per hour (unit: ˚C)
    #[validate(custom = validate_air_temperatures)]
    pub(crate) air_temperatures: Option<Vec<f64>>,

    /// List of diffuse horizontal radiation values, one entry per hour (unit: W/m²)
    #[validate(custom = validate_all_items_in_option_non_negative)]
    pub(crate) diffuse_horizontal_radiation: Option<Vec<f64>>,

    /// A flag to indicate whether direct beam radiation from climate data needs to be converted from horizontal to normal incidence; if normal direct beam radiation values are provided then no conversion is needed
    pub(crate) direct_beam_conversion_needed: Option<bool>,

    /// List of direct beam radiation values, one entry per hour (unit: W/m²)
    #[validate(custom = validate_all_items_in_option_non_negative)]
    pub(crate) direct_beam_radiation: Option<Vec<f64>>,

    /// Latitude of weather station, angle from south (unit: ˚)
    #[validate(minimum = -90.)]
    #[validate(maximum = 90.)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = |u| arb::some_gen_f64(u, -90.0..=90.0)))]
    pub(crate) latitude: Option<f64>,

    /// Longitude of weather station, easterly +ve westerly -ve (unit: ˚)
    #[validate(minimum = -180.)]
    #[validate(maximum = 180.)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = |u| arb::some_gen_f64(u, -180.0..=180.0)))]
    pub(crate) longitude: Option<f64>,

    /// Data splitting the ground plane into segments (8-36), each giving the type, height above
    /// ground level and horizontal distance of the shading objects it contains
    #[validate]
    pub(crate) shading_segments: Option<Vec<ShadingSegment>>,

    /// List of ground reflectivity values, 0 to 1, one entry per hour
    /// Each item represents the fraction of solar radiation incident on the ground that is reflected. Also called the albedo.
    #[validate(custom = validate_all_items_in_option_non_negative)]
    #[validate(custom = |v| validate_all_items_in_option_at_most_n(v, 1.))]
    pub(crate) solar_reflectivity_of_ground: Option<Vec<f64>>,

    /// List of wind directions in degrees where North=0, East=90, South=180, West=270. Values range: 0 to 360. Wind direction is reported by the direction from which it originates, e.g. a southerly (180 degree) wind blows from the south to the north. (unit: ˚)
    #[validate(custom = validate_all_items_in_option)]
    pub(crate) wind_directions: Option<Vec<Orientation360>>,

    /// List of wind speeds, one entry per hour (unit: m/s)
    #[validate(custom = validate_all_items_in_option_non_negative)]
    pub(crate) wind_speeds: Option<Vec<f64>>,
}

impl ExternalConditionsInput {
    pub fn direct_beam_conversion_needed(&self) -> Option<bool> {
        self.direct_beam_conversion_needed
    }

    pub fn air_temperatures(&self) -> Option<&[f64]> {
        self.air_temperatures.as_ref().map(|v| &v[..])
    }

    pub fn wind_speeds(&self) -> Option<&[f64]> {
        self.wind_speeds.as_ref().map(|v| &v[..])
    }

    pub fn wind_directions(&self) -> Option<&[Orientation360]> {
        self.wind_directions.as_ref().map(|v| &v[..])
    }

    pub fn diffuse_horizontal_radiation(&self) -> Option<&[f64]> {
        self.diffuse_horizontal_radiation.as_ref().map(|v| &v[..])
    }

    pub fn direct_beam_radiation(&self) -> Option<&[f64]> {
        self.direct_beam_radiation.as_ref().map(|v| &v[..])
    }

    pub fn solar_reflectivity_of_ground(&self) -> Option<&[f64]> {
        self.solar_reflectivity_of_ground.as_ref().map(|v| &v[..])
    }

    pub fn latitude(&self) -> Option<f64> {
        self.latitude
    }

    pub fn longitude(&self) -> Option<f64> {
        self.longitude
    }

    pub fn shading_segments(&self) -> Option<&[ShadingSegment]> {
        self.shading_segments.as_ref().map(|v| &v[..])
    }

    /// Assert that all required fields are set and valid, allowing the model to run without a weather file.
    pub(crate) fn are_all_fields_set(&self) -> bool {
        [
            self.air_temperatures.is_some(),
            self.diffuse_horizontal_radiation.is_some(),
            self.direct_beam_conversion_needed.is_some(),
            self.direct_beam_radiation.is_some(),
            self.latitude.is_some(),
            self.longitude.is_some(),
            self.shading_segments.is_some(),
            self.solar_reflectivity_of_ground.is_some(),
            self.wind_directions.is_some(),
            self.wind_speeds.is_some(),
        ]
        .iter()
        .all(|whether| *whether)
            && if let Self {
                air_temperatures: Some(air_temperatures),
                diffuse_horizontal_radiation: Some(diffuse_horizontal_radiation),
                direct_beam_radiation: Some(direct_beam_radiation),
                solar_reflectivity_of_ground: Some(solar_reflectivity_of_ground),
                wind_directions: Some(wind_directions),
                wind_speeds: Some(wind_speeds),
                ..
            } = self
            {
                [
                    air_temperatures.len(),
                    diffuse_horizontal_radiation.len(),
                    direct_beam_radiation.len(),
                    solar_reflectivity_of_ground.len(),
                    wind_directions.len(),
                    wind_speeds.len(),
                ]
                .iter()
                .all(|&items| items >= HOURS_IN_YEAR)
            } else {
                false
            }
    }
}

impl From<ExternalConditionsFromFile> for ExternalConditionsInput {
    fn from(weather_file_conditions: ExternalConditionsFromFile) -> Self {
        ExternalConditionsInput {
            air_temperatures: weather_file_conditions.air_temperatures.into(),
            diffuse_horizontal_radiation: weather_file_conditions
                .diffuse_horizontal_radiation
                .into(),
            direct_beam_conversion_needed: Some(
                weather_file_conditions.direct_beam_conversion_needed,
            ),
            direct_beam_radiation: weather_file_conditions.direct_beam_radiation.into(),
            latitude: weather_file_conditions.latitude.into(),
            longitude: weather_file_conditions.longitude.into(),
            shading_segments: None,
            solar_reflectivity_of_ground: weather_file_conditions
                .solar_reflectivity_of_ground
                .into(),
            wind_directions: weather_file_conditions.wind_directions.into(),
            wind_speeds: weather_file_conditions.wind_speeds.into(),
        }
    }
}

fn validate_air_temperatures(
    air_temps: &Option<Vec<f64>>,
) -> Result<(), serde_valid::validation::Error> {
    if air_temps.iter().flatten().all(|&v| v >= -273.15) {
        Ok(())
    } else {
        custom_validation_error("Some air temperatures contained values that were below -273.15˚C.")
    }
}

pub(crate) type InternalGains = IndexMap<ArcStr, InternalGainsDetails>;

#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub(crate) struct InternalGainsDetails {
    #[validate(minimum = 0)]
    #[validate(maximum = 365)]
    pub(crate) start_day: u32,

    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 24.)]
    pub(crate) time_series_step: f64,

    pub(crate) schedule: NumericSchedule,
}

pub(crate) type ApplianceGains = IndexMap<ArcStr, ApplianceGainsDetails>;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub(crate) struct ApplianceGainsDetails {
    /// List of appliance usage events
    #[serde(rename = "Events")]
    #[validate]
    pub(crate) events: Option<Vec<ApplianceGainsEvent>>,

    /// Appliance power consumption when not in use (unit: W)
    #[serde(rename = "Standby")]
    #[validate(minimum = 0.)]
    pub(crate) standby: Option<f64>,

    #[serde(rename = "EnergySupply")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply: ArcStr,

    /// Proportion of appliance demand turned into heat gains (dimensionless, 0-1)
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) gains_fraction: f64,

    /// Load shifting configuration for smart appliance control
    #[serde(rename = "loadshifting")]
    #[validate]
    pub(crate) load_shifting: Option<ApplianceLoadShifting>,

    /// Priority level for load shifting (lower numbers = higher priority)
    pub(crate) priority: Option<isize>,

    /// Power consumption schedule (one entry per hour)
    pub(crate) schedule: Option<NumericSchedule>,

    /// First day of the time series, day of the year, 0 to 365
    #[validate(minimum = 0)]
    #[validate(maximum = 365)]
    pub(crate) start_day: u32,

    /// Timestep of the time series data (unit: hours)
    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 24.)]
    pub(crate) time_series_step: f64,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct ApplianceGainsEvent {
    /// Hours from start of simulation to when the appliance event begins (unit: hours)
    #[validate(minimum = 0.)]
    pub start: f64,

    /// Duration of the appliance event (unit: hours)
    #[validate(exclusive_minimum = 0.)]
    pub duration: f64,

    /// Electrical power consumption during the appliance event (unit: W)
    #[serde(rename = "demand_W")]
    #[validate(exclusive_minimum = 0.)]
    pub demand_w: f64,
}

pub type EnergySupplyInput = IndexMap<ArcStr, EnergySupplyDetails>;

#[derive(Clone, Debug, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub(crate) enum SingleOrMap<T>
where
    T: Clone + Debug + DeserializeOwned + MaybeArbitrary + Serialize + PartialEq + Validate,
{
    Single(#[validate] T),
    Map(
        #[validate(custom = validate_map)]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
        IndexMap<ArcStr, T>,
    ),
}

impl<'de, T> Deserialize<'de> for SingleOrMap<T>
where
    T: Clone + Debug + DeserializeOwned + MaybeArbitrary + Serialize + PartialEq + Validate,
{
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let value = serde_json::Value::deserialize(deserializer)?;

        if let Ok(single) = serde_json::from_value::<T>(value.clone()) {
            return Ok(SingleOrMap::Single(single));
        }

        serde_json::from_value::<IndexMap<ArcStr, T>>(value)
            .map(SingleOrMap::Map)
            .map_err(serde::de::Error::custom)
    }
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields, rename_all = "snake_case")]
#[validate(custom = validate_priority_for_energy_supply)]
#[validate(custom = validate_battery_and_diverter_require_electricity)]
#[validate(custom = validate_power_limit_export_requires_export_capable)]
pub struct EnergySupplyDetails {
    /// Type of fuel
    pub(crate) fuel: FuelType,

    pub(crate) diverter: Option<SingleOrMap<EnergyDiverter>>,

    /// Indicates that an electric battery is present
    #[serde(rename = "ElectricBattery")]
    pub(crate) electric_battery: Option<SingleOrMap<ElectricBattery>>,

    pub factor: Option<CustomEnergySourceFactor>,

    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_vec_of_placeholder_references))]
    pub(crate) priority: Option<Vec<ArcStr>>,

    /// Denotes that this energy supply can export its surplus supply
    pub(crate) is_export_capable: bool,

    /// Level of battery charge above which grid prohibited from charging battery (monthly values) (0 - 1)
    #[validate(custom = validate_threshold_value_fractions)]
    pub(crate) threshold_charges: Option<[f64; 12]>,

    /// Level of battery charge below which battery prohibited from exporting to grid (monthly values) (0 - 1)
    #[validate(custom = validate_threshold_value_fractions)]
    pub(crate) threshold_charges_export: Option<[f64; 12]>,

    ///Grid price above which battery is permitted to export to grid (monthly values) (unit: p/kWh)
    pub(crate) threshold_prices_export: Option<[f64; 12]>,

    /// Grid price below which battery is permitted to charge from grid (monthly values) (unit: p/kWh)
    pub(crate) threshold_prices: Option<[f64; 12]>,

    /// Maximum power limit for importing from the grid to charge batteries,
    /// shared across all batteries on this energy supply connection (unit: kW).
    /// Caps the rate at which batteries draw from the grid during scheduled
    /// charging. When not specified, each battery is limited only by its own
    /// maximum_charge_rate_one_way_trip.
    #[validate(exclusive_minimum = 0.)]
    pub(crate) power_limit_battery_import: Option<f64>,

    /// Maximum AC power that can be exported to the grid, e.g. a Distribution
    /// Network Operator (DNO) export limit. Applies to the whole supply: generation surplus
    /// and battery discharge share this limit. Generation surplus above the limit is
    /// curtailed; battery discharge is throttled so unexported energy is retained as charge.
    /// Omit for no limit (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) power_limit_export: Option<f64>,

    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) tariff: Option<ArcStr>,

    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) tariff_export: Option<ArcStr>,
}

impl EnergySupplyDetails {
    pub fn with_fuel(fuel: FuelType) -> Self {
        Self {
            fuel,
            diverter: None,
            electric_battery: None,
            factor: None,
            priority: None,
            is_export_capable: false,
            threshold_charges: None,
            threshold_prices: None,
            tariff: None,
            threshold_charges_export: None,
            threshold_prices_export: None,
            power_limit_battery_import: None,
            power_limit_export: None,
            tariff_export: None,
        }
    }

    pub fn fuel(&self) -> FuelType {
        self.fuel
    }
}

fn validate_threshold_value_fractions(
    values: &Option<[f64; 12]>,
) -> Result<(), serde_valid::validation::Error> {
    if let Some(values) = values {
        if !values.iter().all(|&v| (0. ..=1.).contains(&v)) {
            return custom_validation_error("Some threshold values for an energy supply contained numbers that were not fractions between 0 and 1 inclusive.");
        }
    }

    Ok(())
}

pub(crate) fn validate_priority_for_energy_supply(
    energy_supply: &EnergySupplyDetails,
) -> Result<(), serde_valid::validation::Error> {
    let priority = if let Some(priority) = energy_supply.priority.as_ref() {
        priority
    } else {
        return Ok(());
    };

    let priority_set: std::collections::HashSet<ArcStr> = priority.iter().cloned().collect();

    let electric_battery_keys: HashSet<ArcStr> = match energy_supply.electric_battery.as_ref() {
        Some(SingleOrMap::Single(_)) => HashSet::from(["ElectricBattery".into()]),
        Some(SingleOrMap::Map(batteries)) => HashSet::from_iter(batteries.keys().cloned()),
        None => HashSet::new(),
    };

    let diverter_keys: HashSet<ArcStr> = match energy_supply.diverter.as_ref() {
        Some(SingleOrMap::Single(_)) => HashSet::from(["diverter".into()]),
        Some(SingleOrMap::Map(diverters)) => HashSet::from_iter(diverters.keys().cloned()),
        None => HashSet::new(),
    };

    if !priority_set.is_superset(&electric_battery_keys) {
        return custom_validation_error("All ElectricBattery keys must all be in priority list.");
    }
    if !priority_set.is_superset(&diverter_keys) {
        return custom_validation_error("All diverter keys must all be in priority list.");
    }

    if priority_set
        != electric_battery_keys
            .union(&diverter_keys)
            .cloned()
            .collect()
    {
        return custom_validation_error(
            "Priority list must only contain keys in either 'ElectricBattery' or 'diverter'.",
        );
    }

    Ok(())
}

pub(crate) fn validate_battery_and_diverter_require_electricity(
    energy_supply: &EnergySupplyDetails,
) -> Result<(), serde_valid::validation::Error> {
    if energy_supply.fuel.is_electric_fuel() {
        return Ok(());
    }
    let mut attachments = Vec::new();
    if energy_supply.electric_battery.is_some() {
        attachments.push("ElectricBattery");
    }
    if energy_supply.diverter.is_some() {
        attachments.push("diverter");
    }
    if !attachments.is_empty() {
        return custom_validation_error(format!(
            "EnergySupply has fuel '{}' but defines {}, which require an electric supply.",
            energy_supply.fuel,
            attachments.join(" and ")
        ));
    }
    Ok(())
}

/// Reject an export power limit on a supply that cannot export.
///
/// An export power limit only constrains surplus sent to the grid, so it is
/// meaningful only when the supply is export-capable.
pub(crate) fn validate_power_limit_export_requires_export_capable(
    energy_supply: &EnergySupplyDetails,
) -> Result<(), serde_valid::validation::Error> {
    if energy_supply.power_limit_export.is_some() && !energy_supply.is_export_capable {
        return custom_validation_error(
            "EnergySupply defines 'power_limit_export' but 'is_export_capable' is false; an export power limit requires an export-capable supply.",
        );
    }
    Ok(())
}

// It's not completely clear at the moment what the difference between fuel type and energy supply type is,
// but electricity and gas each seem to be indicated using different strings between fuel and energy supply
// in the input examples, so keeping them separate for the time being
// (It's also hard to see some of these as types of fuel)
// We expect to reach more clarity when the input specification is finalised.
#[derive(Clone, Copy, Debug, Deserialize_enum_str, Eq, Hash, PartialEq, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum FuelType {
    Electricity,

    MainsGas,

    Custom,

    #[serde(rename = "LPG_bulk")]
    LpgBulk,

    #[serde(rename = "LPG_bottled")]
    LpgBottled,

    #[serde(rename = "LPG_condition_11F")]
    LpgCondition11F,

    HeatingOil,

    UnmetDemand,

    EnergyFromEnvironment,
}

impl FuelType {
    /// Return the broad fuel category for this fuel type.
    ///
    /// Used by heat source constructors to validate that the energy supply
    /// provides an appropriate fuel (e.g. gas/liquid for a combustion boiler,
    /// electricity for a direct electric boiler).
    pub(crate) fn category(&self) -> FuelCategory {
        match self {
            Self::MainsGas | Self::LpgBottled | Self::LpgBulk | Self::LpgCondition11F => {
                FuelCategory::Gaseous
            }
            Self::HeatingOil => FuelCategory::Liquid,
            Self::Electricity | Self::Custom => FuelCategory::Other,
            Self::EnergyFromEnvironment | Self::UnmetDemand => FuelCategory::Virtual,
        }
    }
}

impl From<&EnergySupplyDetails> for FuelType {
    fn from(value: &EnergySupplyDetails) -> Self {
        value.fuel
    }
}

impl From<FuelType> for ArcStr {
    fn from(value: FuelType) -> Self {
        serde_json::to_value(value)
            .unwrap()
            .as_str()
            .unwrap()
            .into()
    }
}

impl TryFrom<EnergySupplyType> for FuelType {
    type Error = anyhow::Error;

    fn try_from(value: EnergySupplyType) -> Result<Self, Self::Error> {
        Ok(match value {
            EnergySupplyType::Electricity => FuelType::Electricity,
            EnergySupplyType::MainsGas => FuelType::MainsGas,
            EnergySupplyType::Custom => FuelType::Custom,
            EnergySupplyType::LpgBulk => FuelType::LpgBulk,
            EnergySupplyType::UnmetDemand => FuelType::UnmetDemand,
            _ => {
                bail!("No fuel type defined to map the energy supply type {value:?}")
            }
        })
    }
}

impl FuelType {
    /// Fuel-type compatibility set used by the validators that check system-to-EnergySupply
    /// pairings. FuelType.CUSTOM is permitted so users can define a fuel outside
    /// the built-in enum without being blocked here — they remain responsible for ensuring the
    /// CUSTOM fuel's physical properties match the system it is assigned to.
    pub fn is_electric_fuel(&self) -> bool {
        ELECTRIC_FUELS.contains(self)
    }
}

const ELECTRIC_FUELS: [FuelType; 2] = [FuelType::Electricity, FuelType::Custom];

#[derive(Clone, Debug, Deserialize, Eq, Hash, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum EnergySupplyType {
    #[serde(rename = "mains elec")]
    Electricity,

    #[serde(rename = "mains gas", alias = "mains_gas")]
    MainsGas,

    #[serde(rename = "_unmet_demand")]
    UnmetDemand,

    #[serde(rename = "custom")]
    Custom,

    #[serde(rename = "bulk LPG")]
    LpgBulk,

    #[serde(rename = "LPG_bottled")]
    LpgBottled,

    #[serde(rename = "LPG_condition_11F")]
    LpgCondition11F,

    #[serde(rename = "heat network")]
    HeatNetwork,

    #[serde(untagged)]
    Other(#[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr))] ArcStr),
}

impl Display for EnergySupplyType {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}",
            serde_json::to_value(self).unwrap().as_str().unwrap()
        )
    }
}

impl From<EnergySupplyType> for ArcStr {
    fn from(value: EnergySupplyType) -> Self {
        serde_json::to_value(value)
            .unwrap()
            .as_str()
            .unwrap()
            .into()
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "PascalCase")]
#[serde(deny_unknown_fields)]
pub(crate) struct EnergyDiverter {
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) heat_source: ArcStr,
    /// Reference to a control schedule of maximum temperature setpoints. References a key in $.Control.
    #[serde(rename = "Controlmax")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) control_max: ArcStr,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum StorageTankType {
    #[serde(rename = "hw cylinder")]
    HotWaterCylinder,
}

impl StorageTankType {
    // implementation here could be derived via serde stuff, but keeping simple/ duplicated for now
    pub fn matches(&self, type_string: &str) -> bool {
        match self {
            StorageTankType::HotWaterCylinder => type_string == "hw cylinder",
        }
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct ElectricBattery {
    /// Usable energy storage capacity of the battery when new, after any reserve held back by the
    /// battery management system or inverter, rather than its nominal capacity. The battery may be
    /// discharged to empty within this capacity (unit: kWh)
    #[validate(exclusive_minimum = 0.)]
    pub capacity: f64,

    /// Charge/discharge round-trip efficiency of the battery system at the AC system level,
    /// measured at the household electricity meter (consistent with IEC 62933-2-1). Must include
    /// all conversion losses including power electronics (rectifier and inverter). DC terminal
    /// efficiency figures (e.g. IEC 61427-2) are not suitable — they exclude power electronics
    /// losses of approximately 5-10 percentage points. (greater than 0, up to 1)
    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 1.)]
    pub charge_discharge_efficiency_round_trip: f64,

    /// The starting age of the battery (in years). State of health declines linearly with age;
    /// an age old enough to take state of health to zero leaves the battery with no usable capacity
    /// and unable to charge or discharge.
    #[validate(minimum = 0.)]
    pub battery_age: f64,

    /// Charging power below which the battery accepts no charge from on-site generation. When the
    /// surplus available to charge the battery is below this figure, none of it is accepted in that
    /// timestep. In a timestep where the battery is charging from the grid, the limit applies to
    /// neither the grid electricity nor the on-site generation (unit: kW)
    #[validate(minimum = 0.)]
    pub minimum_charge_rate_one_way_trip: f64,

    /// The maximum discharge rate one way trip the battery allows (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub maximum_charge_rate_one_way_trip: f64,

    /// The minimum charge rate one way trip the battery allows (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub maximum_discharge_rate_one_way_trip: f64,

    /// The location of the battery (inside/outside)
    pub battery_location: BatteryLocation,

    /// Is charging from the grid possible?
    pub grid_charging_possible: bool,

    /// Is exporting to the grid possible?
    #[serde(default)]
    pub grid_exporting_possible: bool,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "lowercase")]
pub enum BatteryLocation {
    Inside,
    Outside,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct CustomEnergySourceFactor {
    #[serde(rename = "Emissions Factor kgCO2e/kWh")]
    pub emissions_factor_kg_co2e_k_wh: f64,

    #[serde(rename = "Emissions Factor kgCO2e/kWh including out-of-scope emissions")]
    pub emissions_factor_kg_co2e_k_wh_including_out_of_scope_emissions: f64,

    #[serde(rename = "Primary Energy Factor kWh/kWh delivered")]
    pub primary_energy_factor_k_wh_k_wh_delivered: f64,
}

pub type ColdWaterSourceInput = IndexMap<ArcStr, ColdWaterSourceDetails>;

#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub struct ColdWaterSourceDetails {
    /// First day of the time series, day of the year, 0 to 365
    #[validate(minimum = 0)]
    #[validate(maximum = 365)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = |u| arb::gen_int(u, 0..=365)))]
    pub start_day: u32,

    /// List of cold water temperatures, one entry per hour (unit: ˚C)
    #[validate(custom = validate_running_water_temperatures)]
    pub temperatures: Vec<f64>,

    /// Duration in hours (must be within 24-hour period)
    #[validate(minimum = 0.)]
    #[validate(maximum = 24.)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = |u| arb::gen_f64(u, 0.0..=24.)))]
    pub time_series_step: f64,
}

fn validate_running_water_temperatures(
    temps: &[f64],
) -> Result<(), serde_valid::validation::Error> {
    if !temps.iter().all(|&t| (0. ..=100.).contains(&t)) {
        custom_validation_error("Some cold water temperatures contained numbers that were not within the range 0 to 100 inclusive.")
    } else {
        Ok(())
    }
}

pub(crate) type Control = IndexMap<ArcStr, ControlDetails>;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
#[validate(custom = validate_logic_type_for_charge_target)]
pub enum ControlDetails {
    #[serde(rename = "OnOffTimeControl")]
    OnOffTimer {
        allow_null: Option<bool>,

        /// First day of the time series, day of the year, 0 to 365
        #[validate(minimum = 0)]
        #[validate(maximum = 365)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_int(u, 0..=365))
        )]
        start_day: u32,

        #[validate(minimum = 0.)]
        #[validate(maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..=24.))
        )]
        time_series_step: f64,

        /// List of boolean values where true means on, one entry per hour
        schedule: BooleanSchedule,
    },
    #[serde(rename = "OnOffCostMinimisingTimeControl")]
    OnOffCostMinimising {
        /// First day of the time series, day of the year, 0 to 365
        #[validate(minimum = 0)]
        #[validate(maximum = 365)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_int(u, 0..=365))
        )]
        start_day: u32,

        /// Timestep of the time series data (unit: hours)
        #[validate(minimum = 0.)]
        #[validate(maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..=24.))
        )]
        time_series_step: f64,

        /// Number of 'on' hours to be set per day
        #[validate(exclusive_minimum = 0.)]
        #[validate(maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..24.))
        )]
        time_on_daily: f64,

        /// List of cost values (one entry per time_series_step)
        schedule: NumericSchedule,
    },
    #[serde(rename = "SetpointTimeControl")]
    SetpointTimer {
        /// How long before heating period the system should switch on (unit: hours)
        #[validate(minimum = 0.)]
        advanced_start: Option<f64>,

        /// Direction of setpoint change that advanced start also anticipates once a setpoint is
        /// scheduled, by moving to the new setpoint up to advanced_start hours ahead of the change.
        /// If omitted, advanced start anticipates only the start of a scheduled period
        anticipate_setpoint_change: Option<SetpointChangeDirection>,

        /// First day of the time series, day of the year, 0 to 365
        #[validate(minimum = 0)]
        #[validate(maximum = 365)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_int(u, 0..=365))
        )]
        start_day: u32,

        /// Timestep of the time series data (unit: hours)
        #[validate(minimum = 0.)]
        #[validate(maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..=24.))
        )]
        time_series_step: f64,

        /// list of float values (one entry per hour)
        schedule: NumericSchedule,

        #[serde(flatten)]
        #[validate]
        setpoint_bounds: Option<SetpointBoundsInput>,
    },
    #[serde(rename = "ChargeControl")]
    ChargeTarget {
        /// Proportion of the charge targeted for each day
        charge_level: Option<ChargeLevel>,

        #[validate]
        external_sensor: Option<ExternalSensor>,

        logic_type: Option<ControlLogicType>,

        /// Temperature at which charging should stop
        #[validate(minimum = -273.15)]
        temp_charge_cut: Option<f64>,

        /// Temperature delta schedule for charge cut-off adjustment (unit: ˚C)
        temp_charge_cut_delta: Option<Box<NumericSchedule>>,

        /// Indicates from which hour of the day the system starts to target the charge level for the next day rather than the current day
        #[serde(default = "default_charge_calc_time")]
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..24.))
        )]
        charge_calc_time: f64,

        /// First day of the time series, day of the year, 0 to 365
        #[validate(minimum = 0)]
        #[validate(maximum = 365)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_int(u, 0..=365))
        )]
        start_day: u32,

        #[validate(minimum = 0.)]
        #[validate(maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..=24.))
        )]
        time_series_step: f64,

        #[serde(flatten)]
        charge_target_schedule_or_control: ChargeTargetScheduleOrControlReference,
    },
    #[serde(rename = "CombinationTimeControl")]
    CombinationTime { combination: ControlCombinations },
    #[serde(rename = "RangeTimeControl")]
    RangeTimer {
        /// First day of the time series, day of the year, 0 to 365
        #[validate(minimum = 0)]
        #[validate(maximum = 365)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_int(u, 0..=365))
        )]
        start_day: u32,

        #[validate(minimum = 0.)]
        #[validate(maximum = 24.)]
        #[cfg_attr(
            feature = "fuzzing",
            arbitrary(with = |u| arb::gen_f64(u, 0.0..=24.))
        )]
        time_series_step: f64,

        /// How long before heating period the system should switch on (unit: hours)
        #[validate(minimum = 0.)]
        advanced_start: Option<f64>,

        /// Setpoint schedule for lower values with one entry per timestep
        schedule_lower: NumericScheduleOrControlReference,

        /// Setpoint schedule for upper values with one entry per timestep
        schedule_upper: NumericScheduleOrControlReference,
    },
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, PartialEq, Serialize_enum_str)]
#[cfg_attr(test, derive(Eq, Hash))]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "lowercase")]
pub enum SetpointChangeDirection {
    Rising,
    Falling,
}

const fn default_charge_calc_time() -> f64 {
    21.
}

fn validate_logic_type_for_charge_target(
    data: &ControlDetails,
) -> Result<(), serde_valid::validation::Error> {
    if let ControlDetails::ChargeTarget {
        logic_type:
            Some(ControlLogicType::Automatic | ControlLogicType::Celect | ControlLogicType::Hhrsh),
        temp_charge_cut: None,
        ..
    } = data
    {
        custom_validation_error(
            "logic types 'automatic', 'celect' and 'hhrsh' requires temp_charge_cut to be set",
        )
    } else {
        Ok(())
    }
}

/// Enum to encapsulate possible combinations of setpoint data
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
#[validate(custom = validate_setpoint_bounds)]
pub enum SetpointBoundsInput {
    MinAndMax {
        /// Minimum setpoint allowed
        setpoint_min: f64,

        /// Maximum setpoint allowed
        setpoint_max: f64,

        /// If both min and max limits are set but setpoint is not, whether to default to min (false) or max (true)
        default_to_max: bool,
    },
    MinOnly {
        /// Minimum setpoint allowed
        setpoint_min: f64,
    },
    MaxOnly {
        /// Maximum setpoint allowed
        setpoint_max: f64,
    },
}

fn validate_setpoint_bounds(
    bounds: &SetpointBoundsInput,
) -> Result<(), serde_valid::validation::Error> {
    match bounds {
        SetpointBoundsInput::MinAndMax {
            setpoint_min,
            setpoint_max,
            ..
        } if setpoint_max <= setpoint_min => {
            custom_validation_error("setpoint_max must be greater than setpoint_min")
        }
        _ => Ok(()),
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum ChargeLevel {
    Single(f64),
    List(Vec<f64>),
    Schedule(NumericSchedule),
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct ExternalSensor {
    #[validate]
    pub(crate) correlation: Vec<ExternalSensorCorrelation>,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub(crate) struct ExternalSensorCorrelation {
    /// External temperature data point for the corresponding maximum charge level (unit: Celsius)
    #[validate(minimum = -273.15)]
    pub(crate) temperature: f64,

    /// Maximum charge level permitted by the control for a given external temperature
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) max_charge: f64,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct ControlCombinations {
    pub(crate) main: ControlCombination,

    #[serde(flatten)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) references: IndexMap<ArcStr, ControlCombination>,
}

pub(crate) const MAIN_REFERENCE: &str = "main";

impl ControlCombinations {
    pub(crate) fn contains_key(&self, key: &str) -> bool {
        if key == MAIN_REFERENCE {
            return true;
        }
        self.references.contains_key(key)
    }
}

impl Index<&str> for ControlCombinations {
    type Output = ControlCombination;

    fn index(&self, index: &str) -> &Self::Output {
        if index == MAIN_REFERENCE {
            return &self.main;
        }
        &self.references[index]
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct ControlCombination {
    pub(crate) operation: ControlCombinationOperation,

    #[validate(custom = validate_length_minimum_one)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::vec_of_placeholder_references))]
    pub(crate) controls: Vec<ArcStr>,
}

fn validate_length_minimum_one(sources: &[ArcStr]) -> Result<(), serde_valid::validation::Error> {
    validate_length_minimum::<1>(sources)
}

fn validate_length_minimum<const T: usize>(
    sources: &[ArcStr],
) -> Result<(), serde_valid::validation::Error> {
    sources
        .iter()
        .all(|string| string.len() >= T)
        .then_some(())
        .ok_or_else(|| {
            serde_valid::validation::Error::Minimum(Message::new(
                MinimumError::new(T),
                Format::Default,
            ))
        })
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, PartialEq, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "UPPERCASE")]
pub(crate) enum ControlCombinationOperation {
    And,
    Or,
    Xor,
    Not,
    Max,
    Min,
    Mean,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum NumericScheduleOrControlReference {
    Schedule(NumericSchedule),
    ControlReference(
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))] ArcStr,
    ),
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum ChargeTargetScheduleOrControlReference {
    // the ordering here is significant in case JSON containing fields from both variants is passed
    /// The name of the control specifying when the charge control is active
    ChargeTimeControl(
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))] ArcStr,
    ),
    /// NB. The `Schedule` variant here has been marked as being deprecated in the upstream Python as of 1.0.0-alpha9.
    /// List of boolean values where true means 'on' (one entry per hour)
    Schedule(BooleanSchedule),
}

#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct SmartApplianceBattery {
    /// Dictionary of lists containing the battery state of charge for each timestep for each energy supply
    #[validate(custom = validate_battery_state_fractions)]
    #[validate(custom = |v| validate_all_sublists_non_empty(v, "SmartApplianceBattery"))]
    #[validate(custom = |v| validate_map_non_empty(v, "SmartApplianceBattery"))]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub battery_state_of_charge: IndexMap<ArcStr, Vec<f64>>,

    /// Dictionary of lists containing energy sent to the battery from generation for each timestep for each energy supply (unit: kWh)
    #[serde(default)]
    #[validate(custom = |v| validate_all_sublists_non_empty(v, "SmartApplianceBattery"))]
    #[validate(custom = |v| validate_map_non_empty(v, "SmartApplianceBattery"))]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub energy_into_battery_from_generation: IndexMap<ArcStr, Vec<f64>>,

    /// Dictionary of lists containing energy sent to the battery from the grid for each timestep for each energy supply (unit: kWh)
    #[serde(default)]
    #[validate(custom = |v| validate_all_sublists_non_empty(v, "SmartApplianceBattery"))]
    #[validate(custom = |v| validate_map_non_empty(v, "SmartApplianceBattery"))]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub energy_into_battery_from_grid: IndexMap<ArcStr, Vec<f64>>,

    /// Dictionary of lists containing energy drawn from the battery for each timestep for each energy supply (unit: kWh)
    #[serde(default)]
    #[validate(custom = |v| validate_all_sublists_non_empty(v, "SmartApplianceBattery"))]
    #[validate(custom = |v| validate_map_non_empty(v, "SmartApplianceBattery"))]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub energy_out_of_battery: IndexMap<ArcStr, Vec<f64>>,
}

fn validate_battery_state_fractions<T: Eq + Hash>(
    data: &IndexMap<T, Vec<f64>>,
) -> Result<(), serde_valid::validation::Error> {
    data
        .values()
        .flatten()
        .all(|&fraction| (0. ..=1.).contains(&fraction))
        .then_some(())
        .ok_or_else(|| serde_valid::validation::Error::Custom("battery_state_of_charge of SmartApplianceBattery was provided with numbers that were invalid fractions.".to_string()))
}

fn validate_all_sublists_non_empty<T>(
    data: &IndexMap<T, Vec<f64>>,
    struct_type: &str,
) -> Result<(), serde_valid::validation::Error> {
    data
        .values()
        .all(|sublist| !sublist.is_empty())
        .then_some(())
        .ok_or_else(|| serde_valid::validation::Error::Custom(format!("A {struct_type} value had an empty list of numbers provided. Lists must not be empty.")))
}

impl ControlDetails {
    pub(crate) fn start_day(&self) -> anyhow::Result<u32> {
        match self {
            ControlDetails::OnOffTimer { start_day, .. } => Ok(*start_day),
            ControlDetails::OnOffCostMinimising { start_day, .. } => Ok(*start_day),
            ControlDetails::SetpointTimer { start_day, .. } => Ok(*start_day),
            ControlDetails::ChargeTarget { start_day, .. } => Ok(*start_day),
            _ => Err(anyhow!("Start day was not available")),
        }
    }

    pub(crate) fn time_series_step(&self) -> anyhow::Result<f64> {
        match self {
            ControlDetails::OnOffTimer {
                time_series_step, ..
            } => Ok(*time_series_step),
            ControlDetails::OnOffCostMinimising {
                time_series_step, ..
            } => Ok(*time_series_step),
            ControlDetails::SetpointTimer {
                time_series_step, ..
            } => Ok(*time_series_step),
            ControlDetails::ChargeTarget {
                time_series_step, ..
            } => Ok(*time_series_step),
            _ => Err(anyhow!("Time series step was not available")),
        }
    }

    pub(crate) fn numeric_schedule(&self) -> anyhow::Result<&NumericSchedule> {
        match self {
            ControlDetails::OnOffCostMinimising { schedule, .. } => Ok(schedule),
            ControlDetails::SetpointTimer { schedule, .. } => Ok(schedule),
            _ => Err(anyhow!("Numeric schedule was not available")),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum ControlLogicType {
    #[default]
    Manual,
    Automatic,
    Celect,
    // high heat retention storage heater
    Hhrsh,
    HeatBattery,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub(crate) struct SmartApplianceControlDetails {
    /// List of names of all appliance objects in the simulation
    #[serde(rename = "Appliances")]
    pub(crate) appliances: Vec<ApplianceKey>,

    #[serde(rename = "battery24hr")]
    #[validate]
    pub(crate) battery_24hr: SmartApplianceBattery,

    /// Dictionary of lists containing demand per end user for each timestep for each energy supply (unit: W)
    #[validate(custom = |v| validate_all_sublists_non_empty(v, "SmartApplianceControlDetails"))]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) non_appliance_demand_24hr: IndexMap<ArcStr, Vec<f64>>,

    /// Dictionary of lists containing expected power for appliances for each energy supply, for the entire length of the simulation (unit: W)
    #[validate(custom = |v| validate_all_sublists_non_empty(v, "SmartApplianceControlDetails"))]
    #[validate(custom = |v| validate_map_non_empty(v, "SmartApplianceControlDetails"))]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) power_timeseries: IndexMap<ArcStr, Vec<f64>>,

    /// Timestep of the power time series (unit: hours)
    #[validate(minimum = 0.)]
    #[validate(maximum = 24.)]
    pub(crate) time_series_step: f64,
}

fn validate_map_non_empty<T, U>(
    data: &IndexMap<T, U>,
    struct_type: &str,
) -> Result<(), serde_valid::validation::Error> {
    (!data.is_empty()).then_some(()).ok_or_else(|| {
        serde_valid::validation::Error::Custom(format!(
            "A {struct_type} value contained a field of a map (object) type that was empty."
        ))
    })
}

pub type HotWaterSource = IndexMap<ArcStr, HotWaterSourceDetails>;

#[derive(Clone, Deserialize_enum_str, PartialEq, Debug, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum BoilerHotWaterTest {
    #[serde(rename = "M&L")]
    ML,
    #[serde(rename = "M&S")]
    MS,
    #[serde(rename = "M_only")]
    MOnly,
    #[serde(rename = "No_additional_tests")]
    NoAdditionalTests,
}

#[derive(Clone, Copy, Debug, Default, Deserialize_enum_str, PartialEq, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum CombiBoilerType {
    #[default]
    Instantaneous,
    KeepHot,
    Storage,
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, PartialEq, Serialize_enum_str, Default)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum CombiKeepHotFuel {
    #[default]
    MainBoilerFuel,
    Electricity,
    Mixed,
}

#[derive(Clone, Debug, Deserialize, Serialize, Validate, PartialEq)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[validate(custom = validate_heat_source_positions)]
#[validate(custom = check_integral_heat_exchanger_for_storage_tank)]
#[validate(custom = validate_heat_source)]
pub struct StorageTankDetails {
    #[serde(rename = "ColdWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) cold_water_source: ArcStr,

    /// Map of heating systems connected to the storage tank
    #[serde(rename = "HeatSource")]
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) heat_source: IndexMap<ArcStr, HotWaterHeatSource>,

    /// Measured standby losses due to cylinder insulation at standardised conditions (unit: kWh/24h)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) daily_losses: f64,

    /// Surface area of the heat exchanger within the storage tank (unit: m²)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) heat_exchanger_surface_area: Option<f64>,

    /// Initial temperature of the storage tank at the start of simulation (unit: ˚C)
    #[validate(minimum = 0.)]
    #[validate(maximum = 100.)]
    pub(crate) init_temp: f64,

    /// List of primary pipework components connected to the storage tank
    #[validate]
    pub(crate) primary_pipework: Option<Vec<WaterPipework>>,

    /// Total volume of tank (unit: litre)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) volume: f64,
}

impl StorageTankDetails {
    pub(crate) fn cold_water_source(&self) -> &ArcStr {
        &self.cold_water_source
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[validate(custom = check_integral_heat_exchanger_for_smart_hot_water_tank)]
#[validate(custom = validate_thermostat_positions_absent)]
pub struct SmartHotWaterTankDetails {
    #[serde(rename = "ColdWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) cold_water_source: ArcStr,

    #[serde(rename = "EnergySupply_pump")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply_pump: ArcStr,

    /// Dictionary of heating systems connected to the smart hot water tank
    #[serde(rename = "HeatSource")]
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) heat_source: IndexMap<ArcStr, HotWaterHeatSource>,

    /// Daily standby losses due to tank insulation at standardised conditions (unit: kWh/24h)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) daily_losses: f64,

    /// Surface area of the heat exchanger within the smart hot water tank (unit: m²)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) heat_exchanger_surface_area: Option<f64>,

    /// Initial temperature of the smart hot water tank at the start of simulation (unit: ˚C)
    #[validate(minimum = 0.)]
    #[validate(maximum = 100.)]
    pub(crate) init_temp: f64,

    /// Maximum flow rate of the pump (unit: litre/minute)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) max_flow_rate_pump_l_per_min: f64,

    /// Electrical power consumption of the pump (unit: kW)
    #[serde(rename = "power_pump_kW")]
    #[validate(exclusive_minimum = 0.)]
    pub(crate) power_pump_kw: f64,

    /// List of primary pipework components connected to the smart hot water tank
    #[validate]
    pub(crate) primary_pipework: Option<Vec<WaterPipeworkSimple>>,

    /// Reference to a control schedule of maximum state of charge values
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) temp_setpnt_max: ArcStr,

    /// Temperature below which water is considered unusable (unit: ˚C)
    #[validate(minimum = 0.)]
    #[validate(maximum = 100.)]
    pub(crate) temp_usable: f64,

    /// Total volume of tank (unit: litre)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) volume: f64,
}

impl SmartHotWaterTankDetails {
    pub fn cold_water_source(&self) -> &str {
        &self.cold_water_source
    }
}

/// Check the heat-exchanger area against whether the tank is integral.
fn check_integral_heat_exchanger_for_smart_hot_water_tank(
    smart_hot_water_tank: &SmartHotWaterTankDetails,
) -> Result<(), serde_valid::validation::Error> {
    validate_heat_exchanger_area_against_integral(
        &smart_hot_water_tank.heat_source,
        smart_hot_water_tank.heat_exchanger_surface_area,
    )
}

fn check_integral_heat_exchanger_for_storage_tank(
    storage_tank: &StorageTankDetails,
) -> Result<(), serde_valid::validation::Error> {
    validate_heat_exchanger_area_against_integral(
        &storage_tank.heat_source,
        storage_tank.heat_exchanger_surface_area,
    )
}

/// Disallow multiple wet heat sources until per-heat-source pipework is modelled.
fn validate_heat_source(
    storage_tank: &StorageTankDetails,
) -> Result<(), serde_valid::validation::Error> {
    let wet_heat_source_count = storage_tank
        .heat_source
        .values()
        .filter(|heat_source| {
            !matches!(
                heat_source,
                HotWaterHeatSource::SolarThermalSystem { .. }
                    | HotWaterHeatSource::ImmersionHeater { .. }
            )
        })
        .count();

    if wet_heat_source_count > 1 {
        return custom_validation_error("Only one wet heat source is allowed on a storage tank");
    }

    Ok(())
}

/// Check the tank heat-exchanger surface area against each hot-water-only heat pump.
///
/// A hot-water-only heat pump de-rates its efficiency by comparing the installed
/// heat-exchanger surface area against the value held in the database. That comparison
/// only applies where the tank is separate from the heat pump; a tank integral to the
/// heat pump is tested as a single unit to EN 16147, so no de-rating applies. To keep the
/// two cases unambiguous, a separately-installed tank (tank_is_integral False) serving a
/// HeatPump_HWOnly must declare its heat-exchanger surface area, and an integral tank
/// (tank_is_integral True) must not.
///
/// Args:
///     heat_source: Heat sources connected to the tank, keyed by name.
///     heat_exchanger_surface_area: Installed heat-exchanger surface area in m², or None
///                                  when not declared.
///
///    Errors if an integral tank declares a heat-exchanger surface area, or a
///    separately-installed tank serving a HeatPump_HWOnly omits it.
fn validate_heat_exchanger_area_against_integral<T>(
    heat_source: &IndexMap<T, HotWaterHeatSource>,
    heat_exchanger_surface_area: Option<f64>,
) -> Result<(), serde_valid::validation::Error>
where
    T: Eq + Hash,
{
    for source in heat_source.values() {
        match source {
            HotWaterHeatSource::HeatPumpHotWaterOnly {
                tank_is_integral, ..
            } => return match (tank_is_integral, heat_exchanger_surface_area) {
                (true, Some(_)) => {
                    custom_validation_error(
                        "heat_exchanger_surface_area must not be set when the tank is integral to the hot-water-only heat pump (tank_is_integral is true)"
                    )
                }
                (false, None) => {
                    custom_validation_error("heat_exchanger_surface_area is required for a separately-installed tank serving a HeatPump_HWOnly heat source (tank_is_integral is false)")
                }
                _ => Ok(()),
            },
            _ => continue,
        };
    }
    Ok(())
}

/// A pre-heated water source is a tank whose stored water feeds another hot water
/// source as its cold-water input. Either tank type is permitted: the engine builds
/// both via the same tank handling as HotWaterSource.
#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type", deny_unknown_fields)]
pub enum PreHeatedWaterSourceDetails {
    StorageTank(StorageTankDetails),
    #[validate]
    SmartHotWaterTank(SmartHotWaterTankDetails),
}

impl PreHeatedWaterSourceDetails {
    pub(crate) fn cold_water_source(&self) -> &str {
        match self {
            PreHeatedWaterSourceDetails::StorageTank(tank) => tank.cold_water_source(),
            PreHeatedWaterSourceDetails::SmartHotWaterTank(tank) => tank.cold_water_source(),
        }
    }

    pub(crate) fn heat_source(&self) -> &IndexMap<ArcStr, HotWaterHeatSource> {
        match self {
            PreHeatedWaterSourceDetails::StorageTank(StorageTankDetails {
                heat_source, ..
            }) => heat_source,
            PreHeatedWaterSourceDetails::SmartHotWaterTank(SmartHotWaterTankDetails {
                heat_source,
                ..
            }) => heat_source,
        }
    }
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, Educe, PartialEq, Serialize, Validate)]
#[educe(Default)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
#[validate(custom = validate_dhw_tests_inputs)]
pub enum HotWaterSourceDetails {
    StorageTank {
        #[serde(flatten)]
        #[validate]
        details: StorageTankDetails,
    },
    SmartHotWaterTank {
        #[serde(flatten)]
        #[validate]
        details: SmartHotWaterTankDetails,
    },
    CombiBoiler {
        #[serde(rename = "ColdWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        cold_water_source: ArcStr,

        #[serde(rename = "HeatSourceWet")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        heat_source_wet: ArcStr,

        // TODO: From python
        // storage type input will be needed when storage combis are fully implemented
        //combi_storage_type: Annotated[
        //    CombiStorageType | None,
        //    Field(
        //        description="For storage combis, whether the store is primary or secondary",
        //    ),
        //] = None
        /// Type of separate domestic hot water test performed on the combi boiler (M&L, M&S, M_only, or No_additional_tests)
        #[serde(rename = "separate_DHW_tests")]
        separate_dhw_tests: BoilerHotWaterTest,

        /// Rejected energy factor 1 for combi boiler efficiency calculations (unit: kWh)
        /// NB. Python input.py lists this as optional, but there is no CombiBoiler variant that does not require it, so marking as required here
        #[validate(minimum = 0.)]
        rejected_energy_1: f64,

        /// Storage loss factor 1 for combi boiler efficiency calculations (unit: kWh/day)
        #[validate(minimum = 0.)]
        storage_loss_factor_1: Option<f64>,

        /// Storage loss factor 2 for combi boiler efficiency calculations (unit: kWh/day)
        #[validate(minimum = 0.)]
        storage_loss_factor_2: Option<f64>,

        /// Rejected energy factor 3 for combi boiler efficiency calculations (dimensionless)
        rejected_factor_3: Option<f64>,

        /// Temperature setpoint for the combi boiler hot water output (unit: ˚C)
        #[validate(minimum = 0.)]
        #[validate(maximum = 100.)]
        setpoint_temp: f64,

        /// Daily hot water usage for the combi boiler system (unit: litre/day)
        #[serde(rename = "daily_HW_usage")]
        #[validate(exclusive_minimum = 0.)]
        daily_hw_usage: f64,

        #[serde(flatten, deserialize_with = "deserialize_default_from_empty_object")]
        combi_type_specific_details: CombiTypeSpecificDetails,
    },
    #[serde(rename = "HIU")]
    Hiu {
        #[serde(rename = "ColdWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        cold_water_source: ArcStr,

        #[serde(rename = "HeatSourceWet")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        heat_source_wet: ArcStr,

        /// Temperature setpoint for the HIU hot water output (unit: ˚C)
        #[validate(minimum = 0.)]
        #[validate(maximum = 100.)]
        setpoint_temp: Option<f64>,
    },
    #[educe(Default)]
    PointOfUse {
        /// Thermal efficiency of the point-of-use water heater (dimensionless, fixed at 1)
        #[educe(Default = 1.)]
        #[validate(minimum = 1.)]
        #[validate(maximum = 1.)]
        efficiency: f64,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        #[serde(rename = "ColdWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        cold_water_source: ArcStr,

        /// Temperature setpoint for the point-of-use water heater output (unit: ˚C)
        #[validate(minimum = 0.)]
        #[validate(maximum = 100.)]
        setpoint_temp: f64,
    },
    HeatBattery {
        #[serde(rename = "ColdWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        cold_water_source: ArcStr,

        #[serde(rename = "HeatSourceWet")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        heat_source_wet: ArcStr,

        /// Temperature setpoint for the heat battery hot water output (unit: ˚C)
        #[validate(minimum = 0.)]
        #[validate(maximum = 100.)]
        setpoint_temp: f64,
    },
}

impl HotWaterSourceDetails {
    pub fn contains_heat_source(&self, source_key: &str) -> bool {
        match self {
            HotWaterSourceDetails::StorageTank {
                details: StorageTankDetails { heat_source, .. },
            } => heat_source.contains_key(source_key),
            HotWaterSourceDetails::SmartHotWaterTank {
                details: SmartHotWaterTankDetails { heat_source, .. },
            } => heat_source.contains_key(source_key),
            _ => false,
        }
    }

    /// Provides access to check if provided string can be found within the name of a heat source wet, if applicable
    pub fn contains_heat_source_wet_reference(&self, source_key_part: &str) -> bool {
        match self {
            HotWaterSourceDetails::CombiBoiler {
                heat_source_wet, ..
            } => heat_source_wet.contains(source_key_part),
            HotWaterSourceDetails::Hiu {
                heat_source_wet, ..
            } => heat_source_wet.contains(source_key_part),
            HotWaterSourceDetails::HeatBattery {
                heat_source_wet, ..
            } => heat_source_wet.contains(source_key_part),
            _ => false,
        }
    }
}

#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "combi_boiler_type")]
pub enum CombiTypeSpecificDetails {
    #[default]
    Instantaneous,
    KeepHot {
        /// For combi boilers with keep hot facility, the fuel that maintains the keep hot temperature.
        combi_keep_hot_fuel: CombiKeepHotFuel,

        /// Number of hours the timed keep-hot facility was active during testing (unit: hours)
        keep_hot_test_hours: f64,

        /// Reference to a time control object containing a schedule of booleans describing when a combi boiler keep-hot facility is on.
        #[serde(rename = "Control_keep_hot")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        control_keep_hot: Option<ArcStr>,
    },
    Storage {
        /// For storage combis, whether losses from the store are included in test data.
        combi_storage_loss_in_test: bool,

        /// Volume of the internal hot water store (unit: litres)
        store_volume: f64,
    },
}

impl From<PreHeatedWaterSourceDetails> for HotWaterSourceDetails {
    fn from(hws: PreHeatedWaterSourceDetails) -> Self {
        match hws {
            PreHeatedWaterSourceDetails::StorageTank(details) => {
                HotWaterSourceDetails::StorageTank { details }
            }
            PreHeatedWaterSourceDetails::SmartHotWaterTank(details) => {
                HotWaterSourceDetails::SmartHotWaterTank { details }
            }
        }
    }
}

fn validate_dhw_tests_inputs(
    hw_source_details: &HotWaterSourceDetails,
) -> Result<(), serde_valid::validation::Error> {
    let (separate_dhw_tests, rejected_factor_3, storage_loss_factor_1, storage_loss_factor_2) =
        if let HotWaterSourceDetails::CombiBoiler {
            separate_dhw_tests,
            rejected_factor_3,
            storage_loss_factor_1,
            storage_loss_factor_2,
            ..
        } = hw_source_details
        {
            (
                separate_dhw_tests,
                rejected_factor_3,
                storage_loss_factor_1,
                storage_loss_factor_2,
            )
        } else {
            return Ok(());
        };
    if matches!(
        separate_dhw_tests,
        BoilerHotWaterTest::ML | BoilerHotWaterTest::MS
    ) {
        if rejected_factor_3.is_none() || storage_loss_factor_2.is_none() {
            return custom_validation_error("Loss factors r1, F2, and F3 are required when a combi boiler is tested to two profiles.");
        } else if storage_loss_factor_1.is_some() {
            return custom_validation_error(
                "storage_loss_factor_1 invalid input for combis tested to two profiles.",
            );
        }
    } else if matches!(
        separate_dhw_tests,
        BoilerHotWaterTest::MOnly | BoilerHotWaterTest::NoAdditionalTests
    ) {
        if storage_loss_factor_1.is_none() {
            return custom_validation_error(
                "Loss factors r1, and F1, are required when a combi boiler is tested to profile M, or not tested."
            );
        } else if storage_loss_factor_2.is_some() {
            return custom_validation_error(
                "storage_loss_factor_2 invalid input for combis tested to one profile, or not tested."
            );
        } else if rejected_factor_3.is_some() {
            return custom_validation_error(
                "rejected_factor_3 invalid input for combis tested to one profile, or not tested.",
            );
        }
    }

    Ok(())
}

/// Check the heater and thermostat positions of a storage tank's heat sources.
///
/// Every heat source other than a solar thermal system must declare a thermostat position,
/// and it must sit at or above the heater of its own heat source, as heat injected at the
/// heater rises and never reaches a thermostat below it.
///
/// The tank fires its heat sources in order of heater position, so no two may share one.
/// The thermostats must follow the same order as their heaters: a heat source whose heater
/// is higher than another's must not have a lower thermostat. A solar thermal system has no
/// thermostat position, so its heater position is taken in its place: a heat source whose
/// heater is below a solar heat exchanger must not have its thermostat above it, or that
/// heat source would be controlled from higher in the tank than the water the solar loop
/// heats.
fn validate_heat_source_positions(
    storage_tank: &StorageTankDetails,
) -> Result<(), serde_valid::validation::Error> {
    let heat_sources = &storage_tank.heat_source;

    // Every position compared below is declared in the input rather than calculated, so the
    // positions carry no floating-point noise for a tolerance to absorb, and all comparisons
    // are direct. A tolerance would instead admit positions that really do differ: against a
    // heater at 0.25, a thermostat at 0.24999999995 lands a layer lower in a 24 layer tank.
    let mut names_by_heater_position: HashMap<OrderedFloat<f64>, ArcStr> = Default::default();

    // Heater position, thermostat position, name and a label for the thermostat position of
    // each heat source, a solar thermal system's heater position standing in for its
    // thermostat position
    let mut positions_with_thermostat: Vec<(OrderedFloat<f64>, OrderedFloat<f64>, ArcStr, ArcStr)> =
        Default::default();

    for (name, source) in heat_sources {
        let heater_position = source.heater_position();
        if names_by_heater_position.contains_key(&OrderedFloat::from(heater_position)) {
            return custom_validation_error(format!(
                "The heat sources '{}' and '{name}' share heater position ({heater_position})",
                names_by_heater_position[&OrderedFloat::from(heater_position)]
            ));
        }
        names_by_heater_position.insert(OrderedFloat::from(heater_position), name.clone());

        if matches!(source, HotWaterHeatSource::SolarThermalSystem { .. }) {
            positions_with_thermostat.push((
                OrderedFloat::from(heater_position),
                OrderedFloat::from(heater_position),
                name.clone(),
                arcstr::literal!("heater"),
            ));

            continue;
        }

        let thermostat_position = if let Some(thermostat_position) = source.thermostat_position() {
            thermostat_position
        } else {
            return custom_validation_error(format!(
                "thermostat_position is required for heat source '{name}' of a StorageTank"
            ));
        };

        if thermostat_position < heater_position {
            return custom_validation_error(format!("thermostat_position must not be below heater_position ({heater_position}) for heat source '{name}'"));
        }

        positions_with_thermostat.push((
            OrderedFloat::from(heater_position),
            OrderedFloat::from(thermostat_position),
            name.clone(),
            arcstr::literal!("thermostat"),
        ));
    }

    // tuples need to be sorted by their first element (which is default behaviour in Python)
    positions_with_thermostat.sort_by_key(|a| a.0);

    for window in positions_with_thermostat.windows(2) {
        let [(_, thermostat_lower, name_lower, label_lower), (_, thermostat_upper, name_upper, label_upper)] =
            window
        else {
            break; // if there are fewer than two positions, no comparison is possible, so we can just break out
        };

        if thermostat_upper < thermostat_lower {
            return custom_validation_error(format!(
                "The heat source '{name_upper}' has its heater above that of '{name_lower}' but its {label_upper} ({thermostat_upper}) below the {label_lower} of '{name_lower}' ({thermostat_lower})"
            ));
        }
    }

    Ok(())
}

fn validate_thermostat_positions_absent(
    smart_hot_water_tank: &SmartHotWaterTankDetails,
) -> Result<(), serde_valid::validation::Error> {
    for (name, source) in &smart_hot_water_tank.heat_source {
        // logic here is that if a heat source is not a solar thermal system _and_ thermostat_position is set, it should be rejected
        match source {
            HotWaterHeatSource::ImmersionHeater {
                thermostat_position: Some(_),
                ..
            }
            | HotWaterHeatSource::ServiceWaterRegular {
                thermostat_position: Some(_),
                ..
            }
            | HotWaterHeatSource::HeatPumpHotWaterOnly {
                thermostat_position: Some(_),
                ..
            } => {
                return custom_validation_error(format!(
                    "thermostat_position must not be set for heat source '{name}' of a SmartHotWaterTank"
                ));
            }
            _ => continue,
        }
    }

    Ok(())
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub(crate) enum ControlReferences {
    Unified {
        /// Reference to a control schedule with lower and upper temperature setpoints.
        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,
    },
    Bounded {
        /// Reference to a control schedule of minimum temperature setpoints
        #[serde(rename = "Controlmin")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_min: ArcStr,

        /// Reference to a control schedule of maximum temperature setpoints
        #[serde(rename = "Controlmax")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_max: ArcStr,
    },
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub(crate) enum VentAdjustControlReferences {
    Unified {
        /// Reference to a control schedule with lower and upper temperature setpoints
        #[serde(rename = "Control_VentAdjust")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_vent_adjust: ArcStr,
    },
    /// N.B. this option is marked as deprecated as of 1.0.0-alpha9 in the Python
    /// though it is not clear why this deprecation notice is retained there given no benefit in
    /// retaining backwards compatibility in a pre-release version. Given that the job of
    /// the Rust port is to process inputs passed to it at runtime, and this remains a valid option,
    /// it does not make sense to use a `deprecated` Rust attribute here, but it may be that we
    /// can emit a note of the deprecated form of input to consumers of this library.
    Bounded {
        #[serde(rename = "Control_VentAdjustMin")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        control_vent_adjust_min: Option<ArcStr>,

        #[serde(rename = "Control_VentAdjustMax")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        control_vent_adjust_max: Option<ArcStr>,
    },
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
pub(crate) enum HotWaterHeatSource {
    ImmersionHeater {
        /// (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        power: f64,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// Vertical position of the heater within the tank, as a fraction of the tank height (0 = bottom, 1 = top). Dimensionless.
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 1.)]
        heater_position: f64,

        /// Vertical position of the thermostat within the tank, as a fraction of the tank height
        /// (0 = bottom, 1 = top). Dimensionless. Required for a StorageTank, and must be omitted
        /// for a SmartHotWaterTank.
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 1.)]
        thermostat_position: Option<f64>,

        #[serde(flatten)]
        controls: Option<ControlReferences>,
    },
    SolarThermalSystem {
        /// Location of the main part of the collector loop piping
        #[serde(rename = "sol_loc")]
        solar_cell_location: SolarCollectorLoopLocation,

        /// Collector module reference area (unit: m2)
        #[validate(exclusive_minimum = 0.)]
        area_module: f64,

        /// Number of collector modules installed
        #[validate(minimum = 1)]
        modules: usize,

        #[validate(exclusive_minimum = 0.)]
        #[validate(maximum = 1.)]
        peak_collector_efficiency: f64,

        /// Hemispherical incidence angle modifier
        #[validate(exclusive_minimum = 0.)]
        #[validate(maximum = 1.)]
        incidence_angle_modifier: f64,

        /// First order heat loss coefficient
        #[validate(exclusive_minimum = 0.)]
        first_order_hlc: f64,

        /// Second order heat loss coefficient
        #[validate(minimum = 0.)]
        second_order_hlc: f64,

        /// Mass flow rate solar loop (unit: kg/s)
        #[validate(exclusive_minimum = 0.)]
        collector_mass_flow_rate: f64,

        /// Power of collector pump (unit: kW)
        #[validate(minimum = 0.)]
        power_pump: f64,

        /// Power of collector pump controller (unit: kW)
        #[validate(minimum = 0.)]
        power_pump_control: f64,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// Tilt angle (inclination) of the solar thermal panel from horizontal,
        /// measured upwards facing, 0 to 90, in degrees.
        /// 0=horizontal surface, 90=vertical surface.
        /// Needed to calculate solar irradiation at the panel surface.
        #[validate(minimum = 0.)]
        #[validate(maximum = 90.)]
        tilt: f64,

        #[validate]
        orientation360: Orientation360,

        /// Heat loss coefficient of the collector loop piping (unit: W/K)
        #[validate(exclusive_minimum = 0.)]
        solar_loop_piping_hlc: f64,

        /// Vertical position of the heater within the tank, as a fraction of the tank height (0 = bottom, 1 = top). Dimensionless.
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 1.)]
        heater_position: f64,

        /// Reference to a control schedule of maximum temperature setpoints. References a key in $.Control.
        #[serde(rename = "Controlmax")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_max: ArcStr,
    },
    #[serde(rename = "HeatSourceWet")]
    ServiceWaterRegular {
        /// Vertical position of the heater within the tank, as a fraction of the tank height (0 = bottom, 1 = top). Dimensionless
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 1.)]
        heater_position: f64,

        /// User-defined name for this heat source.
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        name: ArcStr,

        /// Upper operating limit for flow temperature (unit: °C). Required where the heat source
        /// is a heat pump; not used by other heat source types.
        #[validate(exclusive_minimum = 0.)]
        temp_flow_limit_upper: Option<f64>,

        /// Vertical position of the thermostat within the tank, as a fraction of the tank height
        /// (0 = bottom, 1 = top). Dimensionless. Required for a StorageTank, and must be omitted
        /// for a SmartHotWaterTank.
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        thermostat_position: Option<f64>,

        /// Reference to a control schedule of minimum temperature setpoints
        #[serde(flatten)]
        controls: Option<ControlReferences>,
    },
    #[serde(rename = "HeatPump_HWOnly")]
    HeatPumpHotWaterOnly {
        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// Standing heat loss (unit: kWh/day)
        #[validate(exclusive_minimum = 0.)]
        daily_losses_declared: f64,

        /// Surface area of heat exchanger stored in the database (unit: m2)
        #[validate(exclusive_minimum = 0.)]
        heat_exchanger_surface_area_declared: Option<f64>,

        /// Whether the heat pump and tank form a single unit that is always installed together (True), rather than the heat pump being installable with a separately-supplied store (False). When True no heat-exchanger de-rating is applied and the tank must omit heat_exchanger_surface_area; when False the tank must declare heat_exchanger_surface_area so the installed exchanger can be compared against the database value.
        #[serde(default)]
        tank_is_integral: bool,

        /// Vertical position of the heater within the tank, as a fraction of the tank height (0 = bottom, 1 = top). Dimensionless.
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 1.)]
        heater_position: f64,

        /// In use factor to be applied to heat pump efficiency
        #[validate(exclusive_minimum = 0.)]
        in_use_factor_mismatch: f64,

        /// (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        power_max: f64,

        /// Tank volume stored in the database (unit: litres)
        #[validate(exclusive_minimum = 0.)]
        tank_volume_declared: f64,

        /// Dictionary with keys denoting tapping profile letter (M or L)
        test_data: HeatPumpHotWaterTestData,

        /// Vertical position of the thermostat within the tank, as a fraction of the tank height (0 = bottom, 1 = top). Dimensionless. Required for StorageTank but not for SmartHotWaterTank.
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        thermostat_position: Option<f64>,

        /// Annual average hot water use for the dwelling (unit: litres/day)
        #[validate(exclusive_minimum = 0.)]
        vol_hw_daily_average: f64,

        /// Reference to a control schedule of minimum temperature setpoints. References a key in $.Control.
        #[serde(flatten)]
        controls: Option<ControlReferences>,
    },
}

impl HotWaterHeatSource {
    pub(crate) fn heater_position(&self) -> f64 {
        match self {
            HotWaterHeatSource::ImmersionHeater {
                heater_position, ..
            } => *heater_position,
            HotWaterHeatSource::SolarThermalSystem {
                heater_position, ..
            } => *heater_position,
            HotWaterHeatSource::ServiceWaterRegular {
                heater_position, ..
            } => *heater_position,
            HotWaterHeatSource::HeatPumpHotWaterOnly {
                heater_position, ..
            } => *heater_position,
        }
    }

    pub(crate) fn thermostat_position(&self) -> Option<f64> {
        match self {
            HotWaterHeatSource::ImmersionHeater {
                thermostat_position,
                ..
            } => *thermostat_position,
            HotWaterHeatSource::SolarThermalSystem { .. } => None,
            HotWaterHeatSource::ServiceWaterRegular {
                thermostat_position,
                ..
            } => *thermostat_position,
            HotWaterHeatSource::HeatPumpHotWaterOnly {
                thermostat_position,
                ..
            } => *thermostat_position,
        }
    }

    pub(crate) fn energy_supply_name(&self) -> Option<&str> {
        match self {
            HotWaterHeatSource::ImmersionHeater { energy_supply, .. } => energy_supply.as_str(),
            HotWaterHeatSource::SolarThermalSystem { energy_supply, .. } => energy_supply.as_str(),
            HotWaterHeatSource::ServiceWaterRegular { .. } => return None,
            HotWaterHeatSource::HeatPumpHotWaterOnly { energy_supply, .. } => {
                energy_supply.as_str()
            }
        }
        .into()
    }
}

/// Location of the main part of the solar thermal collector loop piping.
///
/// This affects the ambient temperature used for heat loss calculations
/// in the collector loop piping.
#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum SolarCollectorLoopLocation {
    #[serde(rename = "OUT")]
    Out,

    #[serde(rename = "HS")]
    Hs,

    #[serde(rename = "NHS")]
    Nhs,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct HeatPumpHotWaterTestData {
    #[serde(rename = "L")]
    pub(crate) l: Option<HeatPumpHotWaterOnlyTestDatum>,

    #[serde(rename = "M")]
    pub(crate) m: HeatPumpHotWaterOnlyTestDatum,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub(crate) struct HeatPumpHotWaterOnlyTestDatum {
    /// CoP measured during EN 16147 test
    #[validate(exclusive_minimum = 0.)]
    pub(crate) cop_dhw: f64,

    /// daily energy requirement (kWh/day) for tapping profile used for test
    #[validate(exclusive_minimum = 0.)]
    pub(crate) hw_tapping_prof_daily_total: f64,

    /// electrical input energy (kWh) measured in EN 16147 test over 24 hrs
    #[validate(exclusive_minimum = 0.)]
    pub(crate) energy_input_measured: f64,

    /// standby power (W) measured in EN 16147 test
    #[validate(exclusive_minimum = 0.)]
    pub(crate) power_standby: f64,

    /// daily hot water vessel heat loss
    /// (kWh/day) for a 45 K temperature difference between vessel
    /// and surroundings, tested in accordance with BS 1566 or
    /// EN 12897 or any equivalent standard. Vessel must be same
    /// as that used during EN 16147 test (unit: kWh/day)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) hw_vessel_loss_daily: f64,
}

#[skip_serializing_none]
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct WaterPipeworkSimple {
    pub location: WaterPipeworkLocation,

    /// (unit: mm)
    #[validate(exclusive_minimum = 0.)]
    pub internal_diameter_mm: f64,

    /// (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub length: f64,

    // remainder of fields are not in the input definition for Python HEM 0.36 but storage tank logic seems to need them for now
    pub external_diameter_mm: Option<f64>,

    pub insulation_thermal_conductivity: Option<f64>,

    pub insulation_thickness_mm: Option<f64>,

    pub surface_reflectivity: Option<bool>,

    pub pipe_contents: Option<PipeworkContents>,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct WaterPipework {
    /// Location of the pipework (internal or external)
    pub location: WaterPipeworkLocation,

    /// (unit: mm)
    #[validate(exclusive_minimum = 0.)]
    pub internal_diameter_mm: f64,

    /// (unit: mm)
    #[validate(exclusive_minimum = 0.)]
    pub external_diameter_mm: f64,

    /// (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub length: f64,

    /// Thermal conductivity of the insulation (unit: W / m K)
    #[validate(exclusive_minimum = 0.)]
    pub insulation_thermal_conductivity: f64,

    /// (unit: mm)
    #[validate(minimum = 0.)]
    pub insulation_thickness_mm: f64,

    pub surface_reflectivity: bool,

    /// Contents of the pipework (water or glycol25)
    pub pipe_contents: PipeworkContents,
}

impl TryFrom<WaterPipeworkSimple> for WaterPipework {
    type Error = anyhow::Error;

    fn try_from(loose: WaterPipeworkSimple) -> Result<Self, Self::Error> {
        Ok(Self {
            location: loose.location,
            internal_diameter_mm: loose.internal_diameter_mm,
            external_diameter_mm: loose
                .external_diameter_mm
                .ok_or_else(|| anyhow!("Missing external_diameter_mm value in water pipework."))?,
            length: loose.length,
            insulation_thermal_conductivity: loose.insulation_thermal_conductivity.ok_or_else(
                || anyhow!("Missing insulation_thermal_conductivity value in water pipework."),
            )?,
            insulation_thickness_mm: loose.insulation_thickness_mm.ok_or_else(|| {
                anyhow!("Missing insulation_thickness_mm value in water pipework.")
            })?,
            surface_reflectivity: loose
                .surface_reflectivity
                .ok_or_else(|| anyhow!("Missing surface_reflectivity value in water pipework."))?,
            pipe_contents: loose
                .pipe_contents
                .ok_or_else(|| anyhow!("Missing pipe_contents value in water pipework."))?,
        })
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum WaterPipeworkLocation {
    #[serde(rename = "internal")]
    Internal,

    #[serde(rename = "external")]
    External,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum PipeworkContents {
    #[serde(rename = "water")]
    Water,

    #[serde(rename = "glycol25")]
    Glycol25,
}

#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub(crate) struct HotWaterDemand {
    #[serde(default, rename = "Shower")]
    #[validate]
    pub(crate) shower: Showers,

    #[serde(default, rename = "Bath")]
    #[validate]
    pub(crate) bath: Baths,

    #[serde(default, rename = "Other")]
    #[validate]
    pub(crate) other_water_use: OtherWaterUses,

    #[serde(default, rename = "Distribution")]
    #[validate]
    pub(crate) water_distribution: WaterDistribution,
}

#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[validate]
pub struct Showers(
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub IndexMap<ArcStr, Shower>,
);

impl Showers {
    /// Provide shower field names as strings.
    pub fn keys(&self) -> Vec<ArcStr> {
        self.0.keys().cloned().collect()
    }

    pub fn name_refers_to_instant_electric_shower(&self, name: &str) -> bool {
        self.0
            .get(name)
            .is_some_and(|shower| matches!(shower, Shower::InstantElectricShower { .. }))
    }
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields, tag = "type")]
pub enum Shower {
    MixerShower {
        /// Shower flow rate (unit: litre/minute)
        #[validate(exclusive_minimum = 0.)]
        flowrate: f64,

        #[serde(rename = "ColdWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        cold_water_source: ArcStr,

        /// Reference to HotWaterSource object that provides hot water to this shower. If only one HotWaterSource is defined, then this will be assumed by default
        #[serde(rename = "HotWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        hot_water_source: Option<ArcStr>,

        #[serde(flatten)]
        wwhrs_config: Option<MixerShowerWwhrsConfiguration>,
    },
    #[serde(rename = "InstantElecShower")]
    InstantElectricShower {
        /// Shower's rated electrical power (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        rated_power: f64,

        #[serde(rename = "ColdWaterSource")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        cold_water_source: ArcStr,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,
    },
}

#[skip_serializing_none]
#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct MixerShowerWwhrsConfiguration {
    /// Reference to a key in Input.WWHRS
    #[serde(rename = "WWHRS")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) waste_water_heat_recovery_system: ArcStr,

    /// WWHRS system configuration for this shower connection
    #[serde(rename = "WWHRS_configuration")]
    pub(crate) wwhrs_configuration: Option<WwhrsConfiguration>,
}

/// WWHRS system configuration
///
///    A - Both shower and water heating system get pre-heated water
///    B - Only shower gets pre-heated water
///    C - Only water heating system gets pre-heated water
#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) enum WwhrsConfiguration {
    #[serde(rename = "A")]
    #[default]
    ShowerAndWaterHeatingSystem,

    #[serde(rename = "B")]
    Shower,

    #[serde(rename = "C")]
    WaterHeatingSystem,
}

#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct Baths(
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub IndexMap<ArcStr, BathDetails>,
);

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct BathDetails {
    /// Volume held by bath (unit: litre)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) size: f64,

    #[serde(rename = "ColdWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) cold_water_source: ArcStr,

    /// Reference to HotWaterSource object that provides hot water to this bath. If only one HotWaterSource is defined, then this will be assumed by default
    #[serde(rename = "HotWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) hot_water_source: Option<ArcStr>,

    /// Tap/outlet flow rate (unit: litre/minute)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) flowrate: f64,
}

#[derive(Clone, Debug, Default, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct OtherWaterUses(
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub IndexMap<ArcStr, OtherWaterUse>,
);

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct OtherWaterUse {
    /// Tap/outlet flow rate (unit: litre/minute)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) flowrate: f64,

    #[serde(rename = "ColdWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) cold_water_source: ArcStr,

    /// Reference to HotWaterSource object that provides hot water to this tapping point. If only one HotWaterSource is defined, then this will be assumed by default
    #[serde(rename = "HotWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) hot_water_source: Option<ArcStr>,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum WaterDistribution {
    List(#[validate] Vec<WaterPipeworkSimple>),
    Map(
        #[validate(custom = validate_map)]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
        IndexMap<ArcStr, Vec<WaterPipeworkSimple>>,
    ),
}

impl Default for WaterDistribution {
    fn default() -> Self {
        Self::Map(Default::default())
    }
}

impl WaterDistribution {
    pub fn items(&self) -> Vec<WaterPipeworkSimple> {
        match self {
            WaterDistribution::List(list) => list.clone(),
            WaterDistribution::Map(map) => map.values().flatten().cloned().collect(),
        }
    }
}

#[skip_serializing_none]
#[derive(Clone, Debug, Default, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(rename_all = "PascalCase")]
pub(crate) struct WaterHeatingEvents {
    /// First day of the events list, day of the year, 0 to 365. If set, event start times will be interpreted as relative to the start of the start day indicated. If not set, event start times will be interpreted as relative to the start of the simulation
    #[serde(default)]
    #[validate(minimum = 0)]
    #[validate(maximum = 365)]
    pub(crate) start_day: Option<u32>,

    /// Dictionary of shower water heating events, where keys are shower names and values are lists of events
    #[serde(default)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    #[validate(custom = validate_map)]
    pub(crate) shower: IndexMap<ArcStr, Vec<WaterHeatingEvent>>,

    /// Dictionary of bath water heating events, where keys are bath names and values are lists of events
    #[serde(default)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    #[validate(custom = validate_map)]
    pub(crate) bath: IndexMap<ArcStr, Vec<WaterHeatingEvent>>,

    /// Dictionary of other water heating events (e.g., taps, sinks), where keys are event names and values are lists of events
    #[serde(default)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    #[validate(custom = validate_map)]
    pub(crate) other: IndexMap<ArcStr, Vec<WaterHeatingEvent>>,
}

#[skip_serializing_none]
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct WaterHeatingEvent {
    /// Hours from start of simulation to when the water heating event begins (unit: hours)
    #[validate(minimum = 0.)]
    pub start: f64,

    /// Duration of the water heating event (unit: minutes)
    #[validate(exclusive_minimum = 0.)]
    pub duration: Option<f64>,

    /// Volume of water for the event (unit: litre)
    #[validate(exclusive_minimum = 0.)]
    pub volume: Option<f64>,

    /// Target temperature for the water heating event (unit: ˚C)
    #[validate(minimum = 0.)]
    #[validate(maximum = 100.)]
    pub temperature: f64,
}

pub type SpaceHeatSystem = IndexMap<ArcStr, SpaceHeatSystemDetails>;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
#[validate(custom = validate_constants_for_instant_electric_heater)]
#[validate(custom = validate_thermal_mass_not_set_for_fancoil)]
pub enum SpaceHeatSystemDetails {
    #[serde(rename = "InstantElecHeater")]
    InstantElectricHeater {
        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,

        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        /// Rated power of the instant electric heater. (Unit: kW)
        #[validate(exclusive_minimum = 0.)]
        rated_power: f64,

        /// Constant from characteristic equation of emitters (e.g. derived from BS EN 442 style tests)
        #[serde(rename = "c")]
        #[validate(exclusive_minimum = 0.)]
        constant: Option<f64>,

        /// Constant from characteristic equation of emitters (e.g. derived from BS EN 442 style tests) per kW of rated power
        #[serde(rename = "c_per_kW")]
        #[validate(exclusive_minimum = 0.)]
        constant_per_kw: Option<f64>,

        /// Exponent from characteristic equation of emitters (e.g. derived from BS EN 442 style tests)
        #[serde(rename = "n")]
        #[validate(exclusive_minimum = 0.)]
        exponent: Option<f64>,

        /// Thermal mass of the heater. (Unit: kWh/K)
        #[validate(minimum = 0.)]
        thermal_mass: Option<f64>,

        /// Thermal mass of the heater. (Unit: kWh/K) per kW of rated power
        #[validate(minimum = 0.)]
        thermal_mass_per_kw: Option<f64>,
    },
    #[serde(rename = "ElecStorageHeater")]
    ElectricStorageHeater {
        #[serde(rename = "ControlCharger")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_charger: ArcStr,

        /// Maximum output of the electric storage heater. (Unit: kW)
        /// Data from test showing the output from the storage heater when it is actively
        /// outputting heat, e.g. damper open / fan running.
        #[validate(custom = |v| validate_dry_core_output(v, "dry_core_max_output"))]
        dry_core_max_output: Vec<[f64; 2]>,

        /// Minimum output of the electric storage heater. (Unit: kW)
        /// Data from test showing the output from the storage heater when not actively
        /// outputting heat, i.e. case losses only
        #[validate(custom = |v| validate_dry_core_output(v, "dry_core_min_output"))]
        dry_core_min_output: Vec<[f64; 2]>,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        air_flow_type: ElectricStorageHeaterAirFlowType,

        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,

        /// Fan power (unit: W)
        #[validate(minimum = 0.)]
        fan_pwr: f64,

        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        /// Number of units installed in the zone.
        #[validate(exclusive_minimum = 0)]
        n_units: u32,

        /// The rated power of the heating element which charges the storage medium with heat (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        pwr_in: f64,

        /// State of charge at initialisation of dry core heat storage (ratio)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        state_of_charge_init: f64,

        /// The rated power output of the instantaneous backup heater (unit: kW)
        #[validate(minimum = 0.)]
        rated_power_instant: f64,

        /// Storage capacity of the electric storage heater. (Unit: kWh)
        #[validate(exclusive_minimum = 0.)]
        storage_capacity: f64,

        /// The zone where the unit(s) is/are installed
        #[serde(rename = "Zone")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        zone: ArcStr,
    },
    WetDistribution {
        #[serde(rename = "HeatSource")]
        #[validate]
        heat_source: SpaceHeatSystemHeatSource,

        /// Fraction of return back into flow water
        #[validate(minimum = 0.)]
        #[validate(exclusive_maximum = 1.)]
        bypass_fraction_recirculated: Option<f64>,

        /// Design flow temperature. (Unit: ˚C)
        #[validate(exclusive_minimum = 0.)]
        design_flow_temp: f64,

        /// Wet emitter details of the heating system.
        #[validate(min_items = 1)]
        #[validate]
        emitters: Vec<WetEmitter>,

        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        #[validate]
        #[validate(custom = reject_external_pipework)]
        pipework: Vec<WaterPipework>,

        #[validate]
        ecodesign_controller: EcoDesignController,

        /// Design temperature difference across the emitters. (Unit: deg C or K)
        #[validate(exclusive_minimum = 0.)]
        temp_diff_emit_dsgn: f64,

        /// Thermal mass of the emitter system not already captured by individual
        /// emitter entries (e.g. thermal mass of a 2-port buffer tank), and always excluding
        /// pipework thermal mass.
        /// This value is summed with the total thermal mass from all individual emitter entries.
        /// Required for radiator systems unless all radiators specify their own thermal_mass or
        /// thermal_mass_per_m.
        /// Optional for UFH-only systems and must not be set when emitters are fancoils. (Unit: kWh/K)
        #[validate(exclusive_minimum = 0.)]
        thermal_mass: Option<f64>,

        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        energy_supply: Option<ArcStr>,

        /// Zone in which the emitters are located. References a key in $.Zone
        #[serde(rename = "Zone")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        zone: ArcStr,

        #[serde(flatten)]
        #[validate]
        flow_data: FlowData,
    },
    WarmAir {
        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        #[serde(rename = "HeatSource")]
        #[validate]
        heat_source: SpaceHeatSystemHeatSource,

        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,
    },
    #[serde(rename = "DryElectricUnderfloorHeating")]
    DryElectricUnderfloorHeater {
        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,

        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        /// Rated power of the underfloor heater. (Unit: kW)
        #[validate(minimum = 0.)]
        rated_power: f64,

        /// The floor area of the emitter. (unit: m²)
        #[validate(minimum = 0.)]
        emitter_floor_area: f64,

        /// Exponent from characteristic equation of emitters (e.g. derived from BS EN 442 style tests)
        #[serde(rename = "n")]
        #[validate(exclusive_minimum = 0.)]
        exponent: f64,

        #[serde(flatten)]
        #[validate]
        constant_fields: UnderfloorHeaterConstantFields,

        #[serde(flatten)]
        #[validate]
        thermal_mass_fields: UnderfloorHeaterThermalMassFields,
    },
}

impl SpaceHeatSystemDetails {
    pub fn control(&self) -> &ArcStr {
        match self {
            SpaceHeatSystemDetails::InstantElectricHeater { control, .. } => control,
            SpaceHeatSystemDetails::ElectricStorageHeater { control, .. } => control,
            SpaceHeatSystemDetails::WetDistribution { control, .. } => control,
            SpaceHeatSystemDetails::WarmAir { control, .. } => control,
            SpaceHeatSystemDetails::DryElectricUnderfloorHeater { control, .. } => control,
        }
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum UnderfloorHeaterConstantFields {
    Absolute {
        /// Constant from characteristic equation of emitters (e.g. derived from BS EN 442 style tests)
        #[serde(rename = "c")]
        #[validate(exclusive_minimum = 0.)]
        constant: f64,
    },
    PerArea {
        /// Constant from characteristic equation of emitters (e.g. derived from BS EN 442 style tests) per square metre of floor area
        #[serde(rename = "c_per_m2")]
        #[validate(exclusive_minimum = 0.)]
        constant_per_m2: f64,
    },
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum UnderfloorHeaterThermalMassFields {
    Absolute {
        /// Thermal mass of the heater. (Unit: kWh/K)
        #[validate(minimum = 0.)]
        thermal_mass: f64,
    },
    PerArea {
        /// Thermal mass of the heater. (Unit: kWh/K) per square metre of floor area
        #[validate(minimum = 0.)]
        thermal_mass_per_m2: f64,
    },
}

fn validate_constants_for_instant_electric_heater(
    space_heat_system: &SpaceHeatSystemDetails,
) -> Result<(), serde_valid::validation::Error> {
    if let SpaceHeatSystemDetails::InstantElectricHeater {
        thermal_mass,
        thermal_mass_per_kw,
        constant,
        constant_per_kw,
        exponent,
        ..
    } = space_heat_system
    {
        if thermal_mass.is_some() || thermal_mass_per_kw.is_some() {
            if constant.is_none() && constant_per_kw.is_none() {
                return custom_validation_error("Constant needed when thermal mass is given");
            }
            if exponent.is_none() {
                return custom_validation_error("Exponent needed when thermal mass is given");
            }
        }
    }

    Ok(())
}

fn validate_thermal_mass_not_set_for_fancoil(
    space_heat_system: &SpaceHeatSystemDetails,
) -> Result<(), serde_valid::validation::Error> {
    if let SpaceHeatSystemDetails::WetDistribution {
        thermal_mass: Some(_),
        emitters,
        ..
    } = space_heat_system
    {
        if emitters
            .iter()
            .any(|emitter| matches!(emitter, WetEmitter::Fancoil { .. }))
        {
            return custom_validation_error(
                "thermal_mass cannot be set when emitters are fancoils; thermal mass is not used in the fancoil calculation"
            );
        }
    }

    Ok(())
}

fn reject_external_pipework(
    pipework: &[WaterPipework],
) -> Result<(), serde_valid::validation::Error> {
    if pipework
        .iter()
        .any(|pipework| matches!(pipework.location, WaterPipeworkLocation::External))
    {
        return custom_validation_error(
            "External space heating pipework is not supported; only internal pipework is modelled.",
        );
    }

    Ok(())
}

fn validate_dry_core_output(
    output_data: &[[f64; 2]],
    field: &str,
) -> Result<(), serde_valid::validation::Error> {
    //ensure body of data has at least 2 pairs
    if output_data.len() < 2 {
        return custom_validation_error(format!(
            "The field {field} for an electric storage heater must have at least 2 pairs of data."
        ));
    }

    // Convert ESH_***_output to NumPy arrays without sorting
    let soc_values = output_data.iter().map(|f| f[0]).collect_vec();

    // Validate that SOC array is in strictly increasing order
    if !soc_values.iter().tuple_windows().all(|(a, b)| a <= b) {
        return custom_validation_error(format!(
            "{field} SOC values must be in increasing order (from 0.0 to 1.0)."
        ));
    }

    // Validate that both SOC arrays start at 0.0 and end at 1.0
    if !relative_eq!(*soc_values.first().unwrap(), 0., max_relative = 1e-9) {
        return custom_validation_error(format!(
            "The first SOC value in {field} must be 0.0 (fully discharged)."
        ));
    }

    if !relative_eq!(*soc_values.last().unwrap(), 1., max_relative = 1e-9) {
        return custom_validation_error(format!(
            "The last SOC value in {field} must be 1.0 (fully charged)."
        ));
    }

    Ok(())
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum FlowData {
    Variable {
        #[serde(rename = "variable_flow")]
        #[cfg_attr(feature = "fuzzing", arbitrary(value = MustBe!(true)))]
        _variable_flow: MustBe!(true),

        /// Maximum flow rate allowed (unit: litres/min)
        #[validate(exclusive_minimum = 0.)]
        max_flow_rate: f64,

        /// Minimum flow rate allowed (unit: litres/min)
        #[validate(exclusive_minimum = 0.)]
        min_flow_rate: f64,
    },
    Design {
        #[serde(rename = "variable_flow")]
        #[cfg_attr(feature = "fuzzing", arbitrary(value = MustBe!(false)))]
        _variable_flow: MustBe!(false),

        /// Constant flow rate if the heat source can't modulate flow rate (unit: l/s)
        #[validate(exclusive_minimum = 0.)]
        design_flow_rate: f64,
    },
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "wet_emitter_type", rename_all = "lowercase")]
pub enum WetEmitter {
    Radiator {
        /// Exponent from characteristic equation of emitters (e.g. derived from BS EN 442 tests)
        #[serde(rename = "n")]
        #[validate(exclusive_minimum = 0.)]
        exponent: f64,

        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        #[validate]
        #[serde(flatten)]
        length_based_fields: LengthBasedRadiatorFields,
    },
    Ufh {
        /// Equivalent thermal mass per m² of floor area for under-floor heating systems (unit: kJ/m²K)
        #[validate(exclusive_minimum = 0.)]
        equivalent_specific_thermal_mass: f64,

        /// Heat output per m² of floor area for under-floor heating systems (unit: W/m²K)
        #[validate(exclusive_minimum = 0.)]
        system_performance_factor: f64,

        /// (unit: m²)
        #[validate(exclusive_minimum = 0.)]
        emitter_floor_area: f64,

        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,
    },
    Fancoil {
        /// Number of units of this specification of fancoil in Zone
        #[serde(default = "default_n_units")]
        #[validate(exclusive_minimum = 0)]
        n_units: usize,

        /// Convective fraction for heating
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        /// Manufacturer's data for fancoil unit
        #[validate]
        fancoil_test_data: FancoilTestData,
    },
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum LengthBasedRadiatorFields {
    // variant ordering here should be taken as significant
    // (serde will use this order to match, and presence thermal_mass_per_m and length will take
    // precedence over thermal_mass)
    HasLength {
        /// The length of the emitter (unit: m)
        #[validate(exclusive_minimum = 0.)]
        length: f64,

        #[validate]
        #[serde(flatten)]
        constant_fields: ConstantFields,

        #[validate]
        #[serde(flatten)]
        thermal_mass_fields: ThermalMassFields,
    },
    NoLength {
        #[serde(rename = "c")]
        #[validate(exclusive_minimum = 0.)]
        // NB. this field is repeated in ConstantFields below to cover case where length is present but c_per_m is not
        constant: f64,

        /// Thermal mass of the radiator (unit: kWh/K)
        // NB. this field is repeated in ThermalMassFields below to cover case where length is present but thermal_mass_per_m is not
        #[validate(exclusive_minimum = 0.)]
        thermal_mass: Option<f64>,
    },
}

impl LengthBasedRadiatorFields {
    pub fn thermal_mass(&self) -> Option<f64> {
        match self {
            LengthBasedRadiatorFields::HasLength {
                thermal_mass_fields:
                    ThermalMassFields {
                        thermal_mass_per_m,
                        thermal_mass,
                    },
                length,
                ..
            } => thermal_mass_per_m
                .map(|thermal_mass_per_m| thermal_mass_per_m * length)
                .or(*thermal_mass),
            LengthBasedRadiatorFields::NoLength { thermal_mass, .. } => *thermal_mass,
        }
    }

    pub fn constant(&self) -> f64 {
        match self {
            LengthBasedRadiatorFields::HasLength {
                constant_fields,
                length,
                ..
            } => constant_fields.constant(*length),
            LengthBasedRadiatorFields::NoLength { constant, .. } => *constant,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct ThermalMassFields {
    /// Thermal mass per meter length of the radiator (unit: kWh/K/m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) thermal_mass_per_m: Option<f64>,

    /// Thermal mass of the radiator (unit: kWh/K)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) thermal_mass: Option<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum ConstantFields {
    // ordering here is necessary as c_per_m takes precedence - enum necessary to make typing enforce at least one match
    PerLength {
        #[serde(rename = "c_per_m")]
        #[validate(exclusive_minimum = 0.)]
        constant_per_m: f64,
    },
    Absolute {
        #[serde(rename = "c")]
        #[validate(exclusive_minimum = 0.)]
        constant: f64,
    },
}

impl ConstantFields {
    fn constant(&self, length: f64) -> f64 {
        match self {
            ConstantFields::PerLength { constant_per_m } => *constant_per_m * length,
            ConstantFields::Absolute { constant } => *constant,
        }
    }
}

// fn validate_radiator_required_fields(
//     data: &WetEmitter,
// ) -> Result<(), serde_valid::validation::Error> {
//     match data {
//         WetEmitter::Radiator {
//             exponent: _exponent,
//             frac_convective: _frac_convective,
//             thermal_mass: _thermal_mass,
//             thermal_mass_per_m,
//             constant,
//             constant_per_m,
//             length,
//         } => {
//             if constant.is_none() && constant_per_m.is_none() {
//                 return custom_validation_error("Must provide 'c' or 'c_per_m'");
//             }
//
//             if constant_per_m.is_some() && length.is_none() {
//                 return custom_validation_error(
//                     "Must specify 'length' when 'constant_per_m'  is provided",
//                 );
//             }
//
//             if thermal_mass_per_m.is_some() && length.is_none() {
//                 return custom_validation_error(
//                     "Must specify 'length' when 'thermal_mass_per_m'  is provided",
//                 );
//             }
//
//             Ok(())
//         }
//         _ => Ok(()),
//     }
// }

const fn default_n_units() -> usize {
    1
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[validate(custom = validate_fancoil_test_data)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct FancoilTestData {
    #[validate]
    pub(crate) fan_speed_data: Vec<FanSpeedData>,

    /// A list of fan powers for which heat output data is provided (unit: W)
    #[serde(rename = "fan_power_W")]
    #[validate(custom = validate_all_items_at_least_zero)]
    pub(crate) fan_power_w: Vec<f64>,
}

fn validate_fancoil_test_data(
    data: &FancoilTestData,
) -> Result<(), serde_valid::validation::Error> {
    // Check all the fan speed lists are of the same length
    if !data
        .fan_speed_data
        .iter()
        .map(|entry| entry.power_output.len())
        .all_equal()
    {
        return custom_validation_error(
            "Fan speed lists of fancoil manufacturer data differ in length",
        );
    }

    if data
        .fan_speed_data
        .first()
        .is_none_or(|entry| entry.power_output.len() != data.fan_power_w.len())
    {
        return custom_validation_error(
            "Fan power data length does not match the length of fan speed data",
        );
    }

    Ok(())
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) struct FanSpeedData {
    /// Difference in temperature between the hot water supplied to the fan coil and the air in the room (unit: Kelvin)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) temperature_diff: f64,

    /// Heat output for a specific test temperature difference (unit: kW)
    #[validate(custom = validate_all_items_non_negative)]
    pub(crate) power_output: Vec<f64>,
}

fn validate_all_items_non_negative(items: &[f64]) -> Result<(), serde_valid::validation::Error> {
    if items.iter().all(|item| item >= &0.) {
        Ok(())
    } else {
        custom_validation_error("All items must be non-negative")
    }
}

fn validate_all_items_at_least_zero(items: &[f64]) -> Result<(), serde_valid::validation::Error> {
    if items.iter().all(|item| item > &0.) {
        Ok(())
    } else {
        custom_validation_error("All items must be at least zero")
    }
}

fn validate_all_items_in_option_non_negative(
    items: &Option<Vec<f64>>,
) -> Result<(), serde_valid::validation::Error> {
    if items.iter().flatten().all(|item| item >= &0.) {
        Ok(())
    } else {
        custom_validation_error("All items must be non-negative")
    }
}

fn validate_all_items_in_option_at_most_n(
    items: &Option<Vec<f64>>,
    n: f64,
) -> Result<(), serde_valid::validation::Error> {
    if items.iter().flatten().all(|item| item <= &n) {
        Ok(())
    } else {
        custom_validation_error("All items must be non-negative")
    }
}

fn validate_all_items_in_option<T: Validate>(
    items: &Option<Vec<T>>,
) -> Result<(), serde_valid::validation::Error> {
    if items.iter().flatten().all(|item| item.validate().is_ok()) {
        Ok(())
    } else {
        custom_validation_error("All items must be valid")
    }
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct SpaceHeatSystemHeatSource {
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) name: ArcStr,

    /// Upper operating limit for flow temperature (unit: °C). Required for a wet distribution
    /// system whose heat source is a heat pump; not used otherwise.
    #[validate(exclusive_minimum = 0.)]
    pub(crate) temp_flow_limit_upper: Option<f64>,
}

#[skip_serializing_none]
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct EcoDesignController {
    pub(crate) ecodesign_control_class: EcoDesignControllerClass,

    /// Minimum outdoor temperature (unit: Celsius)
    #[validate(minimum = -273.15)]
    pub(crate) min_outdoor_temp: Option<f64>,

    /// Maximum outdoor temperature (unit: Celsius)
    #[validate(minimum = -273.15)]
    pub(crate) max_outdoor_temp: Option<f64>,

    /// Minimum flow temperature (unit: Celsius)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) min_flow_temp: Option<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize_repr, PartialEq, Serialize_repr)]
#[repr(u8)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) enum EcoDesignControllerClass {
    /// On/off room thermostat
    ClassI = 1,

    /// Weather compensator with modulating heaters
    ClassII = 2,

    /// Weather compensator with on/off heaters
    ClassIII = 3,

    /// TPI room thermostat with on/off heaters
    ClassIV = 4,

    /// Modulating room thermostat with modulating heaters
    ClassV = 5,

    /// Weather compensator with room sensor for modulating heaters
    ClassVI = 6,

    /// Weather compensator with room sensor for on/off heaters
    ClassVII = 7,

    /// Multi room temperature control with modulating heaters
    ClassVIII = 8,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "lowercase")]
pub enum MVHRLocation {
    Inside,
    Outside,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "kebab-case")]
pub enum ElectricStorageHeaterAirFlowType {
    FanAssisted,
    DamperOnly,
}

pub type ZoneDictionary = IndexMap<ArcStr, ZoneInput>;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
#[validate(custom = validate_system_list_no_duplicates)]
pub struct ZoneInput {
    /// Map of building elements present in the zone (e.g. walls, floors, windows, etc.).
    #[serde(rename = "BuildingElement")]
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) building_elements: IndexMap<ArcStr, BuildingElement>,

    /// Cooling system details of the zone. References a key in $.SpaceCoolSystem
    #[serde(
        rename = "SpaceCoolSystem",
        skip_serializing_if = "SystemReference::is_none",
        default
    )]
    #[validate]
    pub(crate) space_cool_system: SystemReference,

    /// Heating system details of the zone. References a key in $.SpaceHeatSystem
    #[serde(
        rename = "SpaceHeatSystem",
        skip_serializing_if = "SystemReference::is_none",
        default
    )]
    #[validate]
    pub(crate) space_heat_system: SystemReference,

    /// Overall heat transfer coefficient of the thermal bridge (in W/K), or dictionary of linear thermal transmittance details of the thermal bridges in the zone.
    #[serde(rename = "ThermalBridging")]
    #[validate]
    pub(crate) thermal_bridging: ThermalBridging,

    /// Useful floor area of the zone. (Unit: m²)
    #[validate(exclusive_minimum = 0.)]
    pub area: f64,

    /// Basis for zone temperature control.
    #[serde(rename = "temp_setpnt_basis")]
    pub(crate) temp_setpnt_basis: Option<ZoneTemperatureControlBasis>,

    /// Setpoint temperature to use during initialisation (unit: ˚C)
    #[validate(minimum = -273.15)]
    pub(crate) temp_setpnt_init: f64,

    /// Total volume of the zone. (Unit: m³)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) volume: f64,
}

fn validate_system_list_no_duplicates(
    zone: &ZoneInput,
) -> Result<(), serde_valid::validation::Error> {
    if zone
        .space_heat_system
        .has_intersecting_entries_with(&zone.space_cool_system)
    {
        custom_validation_error("Space heat and space cool systems cannot have overlapping entries")
    } else {
        Ok(())
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub(crate) enum SystemReference {
    None(()),
    Single(#[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))] ArcStr),
    Multiple(
        #[validate(unique_items)]
        #[validate(min_items = 1)]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::vec_of_placeholder_references))]
        Vec<ArcStr>,
    ),
}

impl SystemReference {
    fn is_none(&self) -> bool {
        matches!(self, Self::None(_))
    }

    fn has_intersecting_entries_with(&self, other: &Self) -> bool {
        if let (Self::Multiple(a), Self::Multiple(b)) = (self, other) {
            a.iter().any(|a_entry| b.contains(a_entry))
        } else {
            false
        }
    }
}

impl Default for SystemReference {
    fn default() -> Self {
        Self::None(())
    }
}

impl IntoIterator for SystemReference {
    type Item = ArcStr;
    type IntoIter = std::vec::IntoIter<Self::Item>;

    fn into_iter(self) -> Self::IntoIter {
        match self {
            Self::None(_) => vec![].into_iter(),
            Self::Single(s) => vec![s].into_iter(),
            Self::Multiple(v) => v.into_iter(),
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum SpaceHeatControlType {
    #[serde(rename = "livingroom")]
    LivingRoom,

    #[serde(rename = "restofdwelling")]
    RestOfDwelling,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "lowercase")]
pub enum ZoneTemperatureControlBasis {
    // for dry-build temperature
    Air,
    // for operative temperature
    Operative,
}

// From BR 443: The values under "horizontal" apply to heat flow
// directions +/- 30 degrees from horizontal plane.
pub const PITCH_LIMIT_HORIZ_CEILING: f64 = 60.0;
pub const PITCH_LIMIT_HORIZ_FLOOR: f64 = 120.0;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
#[validate(custom = validate_u_value_and_thermal_resistance_floor_construction)]
#[validate(custom = validate_max_window_open_area_for_transparent)]
#[validate(custom = validate_free_area_height_for_transparent)]
#[validate(custom = validate_openable_control_for_transparent)]
pub enum BuildingElement {
    #[serde(rename = "BuildingElementOpaque")]
    Opaque {
        is_unheated_pitched_roof: Option<bool>,

        /// Solar absorption coefficient at the external surface (dimensionless)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        solar_absorption_coeff: f64,

        #[serde(flatten)]
        #[validate]
        u_value_input: UValueInput,

        /// Areal heat capacity (unit: J/m².K)
        #[validate(exclusive_minimum = 0.)]
        areal_heat_capacity: f64,

        /// Mass distribution class of the building element, one of: evenly distributed (D); concentrated on external side (E); concentrated on internal side (I); concentrated on internal and external sides (IE); concentrated in middle (M)
        mass_distribution_class: MassDistributionClass,

        /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚)
        #[validate(minimum = 0.)]
        #[validate(maximum = 180.)]
        pitch: f64,

        #[validate]
        orientation360: Orientation360,

        /// The distance between the ground and the lowest edge of the element (unit: m)
        #[validate(minimum = 0.)]
        base_height: f64,

        /// Area of the building element (m²)
        #[validate(exclusive_minimum = 0.)]
        area: f64,

        /// Height of the building element (m)
        #[validate(exclusive_minimum = 0.)]
        height: f64,

        /// Width of the building element (m)
        #[validate(exclusive_minimum = 0.)]
        width: f64,
    },

    #[serde(rename = "BuildingElementTransparent")]
    Transparent {
        #[serde(flatten)]
        #[validate]
        u_value_input: UValueInput,

        #[serde(rename = "Control_WindowOpenable")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        control_window_openable: Option<ArcStr>,

        /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚
        #[validate(minimum = 0.)]
        #[validate(maximum = 180.)]
        pitch: f64,

        #[validate]
        orientation360: Orientation360,

        /// Total solar energy transmittance of the transparent part of the window
        #[validate(minimum = 0.)]
        g_value: f64,

        /// The frame area fraction of window, ratio of the projected frame area to the overall projected area of the glazed element of the window
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frame_area_fraction: f64,

        /// The distance between the ground and the lowest edge of the element (unit: m)
        #[validate(minimum = 0.)]
        base_height: f64,

        /// Height of the building element (m)
        #[validate(exclusive_minimum = 0.)]
        height: f64,

        /// Width of the building element (m)
        #[validate(exclusive_minimum = 0.)]
        width: f64,

        /// Real openable sections of the window unit, each carrying its own
        /// openable area, free area height and mid-height. A window with no
        /// openable sections (a fixed pane) has an empty list.
        #[validate]
        #[serde(default)]
        window_part_list: Vec<WindowPart>,

        #[validate]
        shading: Vec<WindowShading>,

        #[validate]
        treatment: Option<Vec<WindowTreatment>>,
    },

    #[serde(rename = "BuildingElementGround")]
    Ground {
        /// Area of this building element within the zone (unit: m²)
        #[validate(exclusive_minimum = 0.)]
        area: f64,

        /// Total area of the building element across entire dwelling; if the Floor is divided among several zones, this is the total area across all zones (unit: m²)
        #[validate(exclusive_minimum = 0.)]
        total_area: f64,

        /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚)
        #[validate(minimum = 0.)]
        #[validate(maximum = 180.)]
        pitch: f64,

        /// Steady-state thermal transmittance of floor in accordance with BS EN ISO 13370, including internal surface resistance and the effect of the ground (unit: W/m2.K)
        #[validate(exclusive_minimum = 0.)]
        u_value: f64,

        /// Total thermal resistance of all layers in the floor construction, excluding surface resistances (unit: m².K/W)
        #[validate(exclusive_minimum = 0.)]
        thermal_resistance_floor_construction: f64,

        /// Areal heat capacity of the ground floor element (unit: J/m2.K)
        #[validate(exclusive_minimum = 0.)]
        areal_heat_capacity: f64,

        /// Mass distribution class of the building element, one of: evenly distributed (D); concentrated on external side (E); concentrated on internal side (I); concentrated on internal and external sides (IE); concentrated in middle (M)
        mass_distribution_class: MassDistributionClass,

        /// Perimeter of the floor; calculated for the entire ground floor, even if it is distributed among several zones (unit: m)
        #[validate(exclusive_minimum = 0.)]
        perimeter: f64,

        /// Linear thermal transmittance of the junction between the floor and the walls (unit: W/m.K)
        psi_wall_floor_junc: f64,

        /// Thickness of the walls (unit: m)
        #[validate(exclusive_minimum = 0.)]
        thickness_walls: f64,

        /// Data specific to types of floors
        #[serde(flatten)]
        #[validate]
        floor_data: FloorData,
    },

    #[serde(rename = "BuildingElementAdjacentConditionedSpace")]
    AdjacentConditionedSpace {
        #[validate(exclusive_minimum = 0.)]
        area: f64,

        /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚)
        #[validate(minimum = 0.)]
        #[validate(maximum = 180.)]
        pitch: f64,

        #[serde(flatten)]
        #[validate]
        u_value_input: UValueInput,

        /// Areal heat capacity (J/m².K)
        #[validate(exclusive_minimum = 0.)]
        areal_heat_capacity: f64,

        mass_distribution_class: MassDistributionClass,
    },

    #[serde(rename = "BuildingElementAdjacentUnconditionedSpace_Simple")]
    AdjacentUnconditionedSpace {
        /// Area of this building element (unit: m²)
        #[validate(exclusive_minimum = 0.)]
        area: f64,

        /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚)
        #[validate(minimum = 0.)]
        #[validate(maximum = 180.)]
        pitch: f64,

        #[serde(flatten)]
        #[validate]
        u_value_input: UValueInput,

        /// Effective thermal resistance of unheated space (unit: m².K/W)
        #[validate(exclusive_minimum = 0.)]
        thermal_resistance_unconditioned_space: f64,

        /// Areal heat capacity (unit: J/m2.K)
        #[validate(exclusive_minimum = 0.)]
        areal_heat_capacity: f64,

        mass_distribution_class: MassDistributionClass,
    },

    /// Party wall element for all party wall types, with specific handling for cavity air movement heat loss.
    ///
    /// For cavity party walls, this accounts for non-negligible heat loss due to air movement
    /// within the cavity, as identified by research. The thermal resistance of the
    /// unconditioned space (cavity) is derived from the party wall cavity type and lining type.
    /// Five cavity types are supported:
    ///   solid, unfilled_unsealed, unfilled_sealed, filled_sealed, and defined_resistance.
    /// Two lining types are supported:
    ///   wet_plaster, and dry_lined
    #[serde(rename = "BuildingElementPartyWall")]
    PartyWall {
        /// Tilt angle of the surface from horizontal, between 60 and 120 degrees (wall range), where 90 means vertical (unit: °)
        #[validate(minimum = PITCH_LIMIT_HORIZ_CEILING)]
        #[validate(maximum = PITCH_LIMIT_HORIZ_FLOOR)]
        pitch: f64,

        /// Area of this building element (unit: m²)
        #[validate(exclusive_minimum = 0.)]
        area: f64,

        /// Areal heat capacity (unit: J/m2.K)
        #[validate(exclusive_minimum = 0.)]
        areal_heat_capacity: f64,

        mass_distribution_class: MassDistributionClass,

        #[serde(flatten)]
        #[validate]
        party_wall_cavity_data: PartyWallCavityData,

        #[serde(flatten)]
        #[validate]
        u_value_input: UValueInput,
    },
}

/// Enum to encapsulate when either u_value or thermal_resistance_construction should be provided, but not both
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum UValueInput {
    UValue {
        /// U-value (W/m²·K)
        #[validate(exclusive_minimum = 0.)]
        u_value: f64,
    },
    ThermalResistanceConstruction {
        /// Thermal resistance (m².K/W)
        #[validate(exclusive_minimum = 0.)]
        thermal_resistance_construction: f64,
    },
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "party_wall_cavity_type", rename_all = "snake_case")]
pub enum PartyWallCavityData {
    /// Solid wall or structurally insulated panel
    Solid,
    /// Unfilled cavity with no effective edge sealing
    UnfilledUnsealed {
        party_wall_lining_type: PartyWallLiningType,
    },
    /// Unfilled cavity with effective sealing
    UnfilledSealed {
        party_wall_lining_type: PartyWallLiningType,
    },
    /// Fully filled cavity with effective sealing
    FilledSealed,
    /// Fully filled cavity with no effective edge sealing
    FilledUnsealed {
        party_wall_lining_type: PartyWallLiningType,
    },
    /// User-defined thermal resistance
    DefinedResistance {
        #[validate(exclusive_minimum = 0.)]
        thermal_resistance_cavity: Option<f64>,
    },
}

fn validate_u_value_and_thermal_resistance_floor_construction(
    data: &BuildingElement,
) -> Result<(), serde_valid::validation::Error> {
    // this validation only applies for ground building elements
    if let BuildingElement::Ground {
        u_value,
        thermal_resistance_floor_construction,
        ..
    } = data
    {
        return match calculate_thermal_resistance_of_virtual_layer(*u_value, *thermal_resistance_floor_construction) {
            Ok(_) => Ok(()),
            Err(_) => custom_validation_error(format!("Ground building element provided with u_value {u_value} and thermal_resistance_floor_construction {thermal_resistance_floor_construction} values that were not compatible with each other."))
        };
    }

    Ok(())
}

fn validate_max_window_open_area_for_transparent(
    element: &BuildingElement,
) -> Result<(), serde_valid::validation::Error> {
    let (area, total_open_area) = if let BuildingElement::Transparent {
        height,
        width,
        window_part_list,
        ..
    } = element
    {
        (
            height * width,
            window_part_list
                .iter()
                .map(|part| part.max_window_open_area)
                .sum::<f64>(),
        )
    } else {
        return Ok(());
    };

    if total_open_area > area {
        return custom_validation_error(
            "Sum of max_window_open_area across window_part_list must be less than or equal to the glazed area (height × width)"
        );
    }
    Ok(())
}

/// Check that no openable section's free area height exceeds the element height.
/// A section is an opening within the window, so the vertical extent of its free
/// area cannon be taller than the winder it sits in
fn validate_free_area_height_for_transparent(
    element: &BuildingElement,
) -> Result<(), serde_valid::validation::Error> {
    if let BuildingElement::Transparent {
        height,
        window_part_list,
        ..
    } = element
    {
        for part in window_part_list {
            if part.free_area_height > *height {
                return custom_validation_error(
                    "free_area_height of each window part must be less than or equal to the element height"
                );
            }
        }
    }

    Ok(())
}

/// Check that a window with no openable sections has no window opening control.
/// A fixed pane (empty window_part_list) cannot be opened, so attaching a
/// Control_WindowOpenable to it has no meaning and signals a malformed input.
fn validate_openable_control_for_transparent(
    element: &BuildingElement,
) -> Result<(), serde_valid::validation::Error> {
    if let BuildingElement::Transparent {
        window_part_list,
        control_window_openable,
        ..
    } = element
    {
        if window_part_list.is_empty() && control_window_openable.is_some() {
            return custom_validation_error(
                "Control_WindowOpenable cannot be set on a window with no openable sections (empty window_part_list)"
            );
        }
    }
    Ok(())
}

impl BuildingElement {
    pub fn pitch(&self) -> f64 {
        *match self {
            BuildingElement::Opaque { pitch, .. } => pitch,
            BuildingElement::Transparent { pitch, .. } => pitch,
            BuildingElement::Ground { pitch, .. } => pitch,
            BuildingElement::AdjacentConditionedSpace { pitch, .. } => pitch,
            BuildingElement::AdjacentUnconditionedSpace { pitch, .. } => pitch,
            BuildingElement::PartyWall { pitch, .. } => pitch,
        }
    }

    pub fn u_value(&self) -> Option<f64> {
        match self {
            BuildingElement::Opaque { u_value_input, .. } => {
                if let UValueInput::UValue { u_value } = u_value_input {
                    Some(*u_value)
                } else {
                    None
                }
            }
            BuildingElement::Transparent { u_value_input, .. } => {
                if let UValueInput::UValue { u_value } = u_value_input {
                    Some(*u_value)
                } else {
                    None
                }
            }
            BuildingElement::Ground { u_value, .. } => Some(*u_value),
            BuildingElement::AdjacentConditionedSpace { u_value_input, .. } => {
                if let UValueInput::UValue { u_value } = u_value_input {
                    Some(*u_value)
                } else {
                    None
                }
            }
            BuildingElement::AdjacentUnconditionedSpace { u_value_input, .. } => {
                if let UValueInput::UValue { u_value } = u_value_input {
                    Some(*u_value)
                } else {
                    None
                }
            }
            BuildingElement::PartyWall { u_value_input, .. } => {
                if let UValueInput::UValue { u_value } = u_value_input {
                    Some(*u_value)
                } else {
                    None
                }
            }
        }
    }

    pub fn orientation(&self) -> Option<Orientation360> {
        match self {
            BuildingElement::Opaque {
                orientation360: orientation,
                ..
            } => Some(*orientation),
            BuildingElement::Transparent {
                orientation360: orientation,
                ..
            } => Some(*orientation),
            _ => None,
        }
    }

    #[cfg(test)]
    pub fn remove_window_openable_control(&mut self) {
        if let BuildingElement::Transparent {
            control_window_openable: window_openable_control,
            ..
        } = self
        {
            *window_openable_control = None;
        }
    }
}

pub trait TransparentBuildingElement {
    fn set_window_openable_control(&mut self, control: &str);
    fn is_security_risk(&self) -> bool;
    fn treatment(&mut self) -> Option<Vec<&mut Map<String, JsonValue>>>;
}

pub struct TransparentBuildingElementJsonValue<'a>(pub &'a mut Map<String, JsonValue>);

impl TransparentBuildingElement for TransparentBuildingElementJsonValue<'_> {
    fn set_window_openable_control(&mut self, control: &str) {
        self.0
            .insert("Control_WindowOpenable".to_string(), json!(control));
    }

    fn is_security_risk(&self) -> bool {
        self.0
            .get("security_risk")
            .and_then(|v| v.as_bool())
            .unwrap_or(false)
    }

    fn treatment(&mut self) -> Option<Vec<&mut Map<String, JsonValue>>> {
        self.0
            .get_mut("treatment")
            .and_then(|v| v.as_array_mut())
            .map(|v| v.iter_mut().flat_map(|v| v.as_object_mut()).collect())
    }
}

pub trait GroundBuildingElement {
    fn set_u_value(&mut self, new_u_value: f64);
    fn set_thermal_resistance_floor_construction(&mut self, new_r_f: f64);
    fn set_psi_wall_floor_junc(&mut self, new_psi_wall_floor_junc: f64);
}

pub struct GroundBuildingElementJsonValue<'a>(pub &'a mut Map<String, JsonValue>);

impl GroundBuildingElement for GroundBuildingElementJsonValue<'_> {
    fn set_u_value(&mut self, new_u_value: f64) {
        self.0.insert("u_value".to_string(), json!(new_u_value));
    }

    fn set_thermal_resistance_floor_construction(
        &mut self,
        new_thermal_resistance_floor_construction: f64,
    ) {
        self.0.insert(
            "thermal_resistance_floor_construction".to_string(),
            json!(new_thermal_resistance_floor_construction),
        );
    }

    fn set_psi_wall_floor_junc(&mut self, new_psi_wall_floor_junc: f64) {
        self.0.insert(
            "psi_wall_floor_junc".to_string(),
            json!(new_psi_wall_floor_junc),
        );
    }
}

/// Types of party wall cavity configurations
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub(crate) enum PartyWallCavityType {
    /// Solid wall or structurally insulated panel
    Solid,
    /// Unfilled cavity with no effective edge sealing
    UnfilledUnsealed,
    /// Unfilled cavity with effective sealing
    UnfilledSealed,
    /// Fully filled cavity with effective sealing
    FilledSealed,
    /// Fully filled cavity with no effective edge sealing
    FilledUnsealed,
    /// User-defined thermal resistance
    DefinedResistance,
}

impl From<PartyWallCavityData> for PartyWallCavityType {
    fn from(value: PartyWallCavityData) -> Self {
        match value {
            PartyWallCavityData::Solid => Self::Solid,
            PartyWallCavityData::UnfilledUnsealed { .. } => Self::UnfilledUnsealed,
            PartyWallCavityData::UnfilledSealed { .. } => Self::UnfilledSealed,
            PartyWallCavityData::FilledSealed => Self::FilledSealed,
            PartyWallCavityData::FilledUnsealed { .. } => Self::FilledUnsealed,
            PartyWallCavityData::DefinedResistance { .. } => Self::DefinedResistance,
        }
    }
}

impl PartyWallCavityData {
    pub(crate) fn party_wall_lining_type(&self) -> Option<PartyWallLiningType> {
        match self {
            Self::UnfilledUnsealed {
                party_wall_lining_type,
            }
            | Self::UnfilledSealed {
                party_wall_lining_type,
            }
            | Self::FilledUnsealed {
                party_wall_lining_type,
            } => Some(*party_wall_lining_type),
            _ => None,
        }
    }

    pub(crate) fn thermal_resistance_cavity(&self) -> Option<f64> {
        match self {
            Self::DefinedResistance {
                thermal_resistance_cavity,
            } => *thermal_resistance_cavity,
            _ => None,
        }
    }
}

/// Types of party wall lining
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum PartyWallLiningType {
    WetPlaster,
    DryLined,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum MassDistributionClass {
    D,
    E,
    I,
    IE,
    M,
}
/// A real openable section of a window unit (e.g. an opening sash, a casement,
/// or a top-light), described by its openable area, free area height and mid-height.
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct WindowPart {
    /// Vertical extent of this openable sections free area (unit m)
    #[validate(minimum = 0.)]
    pub free_area_height: f64,

    /// Openable area of this section ignoring the obstructing effect of the frame of the openable part (unit m²)
    #[validate(minimum = 0.)]
    pub max_window_open_area: f64,

    /// Height of the mid-point of this openable section, relative to the base of the ventilation zone (unit m)
    #[validate(exclusive_minimum = 0.)]
    pub mid_height: f64,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct WindowTreatment {
    #[serde(rename = "type")]
    pub(crate) treatment_type: WindowTreatmentType,

    pub(crate) controls: WindowTreatmentControl,

    /// Additional thermal resistance provided by a window treatment (unit: m²K/W)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) delta_r: f64,

    /// Dimensionless factor describing the reduction in the amount of transmitted radiation due to a window treatment
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) trans_red: f64,

    /// Irradiation level above which the window treatment is assumed to be closed (unit: W/m²). References a key in $.Control.
    #[serde(rename = "Control_closing_irrad")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) control_closing_irrad: Option<ArcStr>,

    /// Irradiation level below which a window treatment is assumed to be open (unit: W/m²). References a key in $.Control.
    #[serde(rename = "Control_opening_irrad")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) control_opening_irrad: Option<ArcStr>,

    /// Reference to a time control object containing a schedule of booleans describing when a window treatment is open. References a key in $.Control.
    #[serde(rename = "Control_open")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) control_open: Option<ArcStr>,

    /// Whether the window treatment is open at the start of the simulation; its controls change
    /// it thereafter. A treatment that omits this starts closed.
    #[serde(default)]
    pub(crate) is_open: Option<bool>,

    /// Time delay enforced before a window treatment may be opened after the conditions for its opening are met (unit: hours)
    #[serde(default)]
    pub(crate) opening_delay_hrs: f64,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields, rename_all = "lowercase")]
pub enum WindowTreatmentType {
    Curtains,
    Blinds,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields, rename_all = "snake_case")]
pub enum WindowTreatmentControl {
    Manual,

    ManualMotorised,

    AutoMotorised,

    #[serde(rename = "combined_light_blind_HVAC")]
    CombinedLightBlindHvac,
}

impl WindowTreatmentControl {
    fn is_manual(&self) -> bool {
        matches!(self, Self::Manual | Self::ManualMotorised)
    }

    fn is_automatic(&self) -> bool {
        matches!(self, Self::AutoMotorised | Self::CombinedLightBlindHvac)
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "floor_type")]
#[validate(custom = validate_smart_air_brick_inputs)]
pub enum FloorData {
    #[serde(rename = "Slab_no_edge_insulation")]
    SlabNoEdgeInsulation,

    #[serde(rename = "Slab_edge_insulation")]
    SlabEdgeInsulation {
        #[serde(default)]
        #[validate]
        edge_insulation: Vec<EdgeInsulation>,
    },
    // (non-optional fields in the schema for SuspendedFloor, but values do seem expected)
    #[serde(rename = "Suspended_floor")]
    SuspendedFloor {
        #[validate(exclusive_minimum = 0.)]
        height_upper_surface: f64,

        /// Thermal transmittance of walls above ground in accordance with ISO 6946, i.e. including surface resistances (unit: W/m².K)
        #[serde(rename = "thermal_transm_walls")]
        #[validate(exclusive_minimum = 0.)]
        thermal_transmission_walls: f64,

        /// Area of ventilation openings per perimeter (unit: m²/m)
        #[validate(exclusive_minimum = 0.)]
        area_per_perimeter_vent: f64,

        /// Wind shielding factor. If omitted, inferred from InfiltrationVentilation.shield_class.
        shield_fact_location: Option<WindShieldLocation>,

        /// Reference to a SetpointTimeControl for smart air brick opening ratios (0-1)
        /// Name of a SetpointTimeControl defining smart air brick opening ratios (0 = fully closed, 1 = fully open)
        #[serde(default, rename = "Control_smart_air_brick")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        control_smart_air_brick: Option<ArcStr>,

        /// Status of underfloor vents during airtightness test
        /// Whether underfloor vents were open (true) or closed (false) during the dwelling airtightness pressurisation test. Required when Control_smart_air_brick is specified.
        #[serde(default)]
        vents_open_during_airtightness_test: Option<bool>,

        /// Thermal resistance of insulation on base of underfloor space, excluding surface resistances (unit: m².K/W), Zero when no insulation is present.
        #[serde(rename = "thermal_resist_insul")]
        #[validate(minimum = 0.)]
        thermal_resistance_of_insulation: f64,
    },

    #[serde(rename = "Heated_basement")]
    HeatedBasement {
        /// Depth of basement floor below ground level (unit: m)
        #[validate(exclusive_minimum = 0.)]
        depth_basement_floor: f64,

        /// Thermal resistance of walls of the basement, excluding surface resistances (unit: m².K/W)
        #[serde(rename = "thermal_resist_walls_base")]
        #[validate(exclusive_minimum = 0.)]
        thermal_resistance_of_basement_walls: f64,
    },

    #[serde(rename = "Unheated_basement")]
    UnheatedBasement {
        /// Thermal transmittance of floor above basement in accordance with ISO 6946, i.e. including surface resistances (unit: W/m².K)
        #[serde(rename = "thermal_transm_envi_base")]
        #[validate(exclusive_minimum = 0.)]
        thermal_transmittance_of_floor_above_basement: f64,

        /// Thermal transmittance of walls above ground in accordance with ISO 6946, i.e. including surface resistances (unit: W/m².K)
        #[serde(rename = "thermal_transm_walls")]
        #[validate(exclusive_minimum = 0.)]
        thermal_transmission_walls: f64,

        /// Depth of basement floor below ground level (unit: m)
        #[validate(exclusive_minimum = 0.)]
        depth_basement_floor: f64,

        /// Height of the basement walls above ground level (unit: m)
        #[validate(exclusive_minimum = 0.)]
        height_basement_walls: f64,

        /// Thermal resistance of walls of the basement, excluding surface resistances (unit: m².K/W)
        #[serde(rename = "thermal_resist_walls_base")]
        #[validate(exclusive_minimum = 0.)]
        thermal_resistance_of_basement_walls: f64,
    },
}

fn validate_smart_air_brick_inputs(
    floor_data: &FloorData,
) -> Result<(), serde_valid::validation::Error> {
    if let FloorData::SuspendedFloor {
        control_smart_air_brick: Some(_),
        vents_open_during_airtightness_test: None,
        ..
    } = floor_data
    {
        return custom_validation_error(
            "vents_open_during_airtightness_test must be specified when Control_smart_air_brick is provided"
        );
    }

    Ok(())
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum WindShieldLocation {
    Sheltered,
    Average,
    Exposed,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
pub enum EdgeInsulation {
    #[serde(rename = "horizontal")]
    Horizontal {
        /// (unit: m)
        #[validate(exclusive_minimum = 0.)]
        width: f64,

        /// Thermal resistance of floor edge insulation (unit: m²K/W)
        #[validate(exclusive_minimum = 0.)]
        edge_thermal_resistance: f64,
    },
    #[serde(rename = "vertical")]
    Vertical {
        /// (unit: m)
        #[validate(exclusive_minimum = 0.)]
        depth: f64,

        /// Thermal resistance of floor edge insulation (unit: m²K/W)
        #[validate(exclusive_minimum = 0.)]
        edge_thermal_resistance: f64,
    },
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub enum ThermalBridging {
    Elements(
        #[validate(custom = validate_map)]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
        IndexMap<ArcStr, ThermalBridgingDetails>,
    ),
    Number(f64),
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type", deny_unknown_fields)]
pub enum ThermalBridgingDetails {
    #[serde(rename = "ThermalBridgeLinear")]
    Linear {
        /// Linear thermal transmittance of the thermal bridge. (Unit: W/m.K)
        // NB. this can be positive or negative, so no validation of zero bounds necessary.
        linear_thermal_transmittance: f64,

        /// Length of the thermal bridge over which the linear thermal transmittance applies. (Unit: m)
        #[validate(exclusive_minimum = 0.)]
        length: f64,
    },
    #[serde(rename = "ThermalBridgePoint")]
    Point {
        /// Heat transfer coefficient of the thermal bridge. (Unit: W/K)
        // NB. this can be positive or negative. SAP 2012, Appendix K has negative point thermal bridges.
        #[serde(rename = "heat_transfer_coeff")]
        heat_transfer_coefficient: f64,
    },
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum HeatingControlType {
    #[serde(rename = "SeparateTimeAndTempControl")]
    SeparateTimeAndTemperatureControl,
    #[serde(rename = "SeparateTempControl")]
    SeparateTemperatureControl,
}

pub(crate) type SpaceCoolSystem = IndexMap<ArcStr, SpaceCoolSystemDetails>;

#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(tag = "type", deny_unknown_fields)]
pub(crate) enum SpaceCoolSystemDetails {
    AirConditioning {
        /// Maximum cooling capacity of the system (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        cooling_capacity: f64,

        /// Efficiency of the air conditioning system. SEER (Seasonal energy efficiency ratio)
        #[validate(exclusive_minimum = 0.)]
        efficiency: f64,

        /// Convective fraction for cooling
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        frac_convective: f64,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,
    },
}

impl SpaceCoolSystemDetails {
    pub fn control(&self) -> &ArcStr {
        match self {
            SpaceCoolSystemDetails::AirConditioning { control, .. } => control,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum WaterHeatingSchedule {
    AllDay,
    HeatingHours,
}

pub type HeatSourceWet = IndexMap<ArcStr, HeatSourceWetDetails>;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[allow(clippy::large_enum_variant)]
#[serde(tag = "type")]
#[validate(custom = validate_backup_configuration)]
pub enum HeatSourceWetDetails {
    HeatPump {
        /// Optional buffer tank configuration for the heat pump system
        #[serde(rename = "BufferTank")]
        #[validate(custom = validate_boxed_in_option)]
        buffer_tank: Option<Box<HeatPumpBufferTank>>,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// References a key in $.EnergySupply for heat network energy supply
        #[serde(rename = "EnergySupply_heat_network")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        energy_supply_heat_network: Option<ArcStr>,

        /// References a key in $.MechanicalVentilation
        #[serde(rename = "MechanicalVentilation")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
        mechanical_ventilation: Option<ArcStr>,

        /// Type of backup control for the heat pump system
        #[serde(rename = "backup_ctrl_type")]
        backup_control_type: HeatPumpBackupControlType,

        /// Optional boiler configuration used as backup for the heat pump
        #[validate(custom = validate_boxed_in_option)]
        boiler: Option<Box<HeatPumpBoiler>>,

        /// Maximum temperature for exhaust air heat pump mixed operation (unit: ˚C)
        #[validate(minimum = -273.15)]
        eahp_mixed_max_temp: Option<f64>,

        /// Minimum temperature for exhaust air heat pump mixed operation (unit: ˚C)
        #[validate(minimum = -273.15)]
        eahp_mixed_min_temp: Option<f64>,

        /// Minimum modulation rate at 20°C flow temperature (dimensionless, 0-1)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        min_modulation_rate_20: Option<f64>,

        /// Minimum modulation rate at 35°C flow temperature (dimensionless, 0-1)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        min_modulation_rate_35: Option<f64>,

        /// Minimum modulation rate at 55°C flow temperature (dimensionless, 0-1)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        min_modulation_rate_55: Option<f64>,

        /// Minimum temperature difference between flow and return for heat pump operation (unit: K)
        #[validate(minimum = 0.)]
        min_temp_diff_flow_return_for_hp_to_operate: f64,

        /// Whether the heat pump uses modulating control
        modulating_control: bool,

        /// Power consumption of crankcase heater (unit: kW)
        #[validate(minimum = 0.)]
        power_crankcase_heater: f64,

        /// Power consumption of heating circuit pump (unit: kW)
        #[validate(minimum = 0.)]
        #[serde(default = "default_power_heating_circ_pump")]
        power_heating_circ_pump: f64,

        /// Power consumption of warm air fan (unit: kW)
        #[validate(minimum = 0.)]
        power_heating_warm_air_fan: Option<f64>,

        /// Maximum backup power (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        power_max_backup: Option<f64>,

        /// Power consumption when heat pump is off (unit: kW)
        #[validate(minimum = 0.)]
        power_off: f64,

        /// Power consumption of source circuit pump (unit: kW)
        #[validate(minimum = 0.)]
        power_source_circ_pump: f64,

        /// Power consumption in standby mode (unit: kW)
        #[validate(minimum = 0.)]
        power_standby: f64,

        /// Type of heat sink for the heat pump
        sink_type: HeatPumpSinkType,

        /// Type of heat source for the heat pump
        source_type: HeatPumpSourceType,

        /// Distribution temperature for heat network (unit: ˚C)
        #[validate(exclusive_minimum = 0.)]
        temp_distribution_heat_network: Option<f64>,

        /// Lower temperature limit for heat pump operation (unit: ˚C)
        #[validate(minimum = -273.15)]
        temp_lower_operating_limit: f64,

        /// Maximum return feed temperature (unit: ˚C)
        #[validate(exclusive_minimum = 0.)]
        temp_return_feed_max: Option<f64>,

        #[serde(rename = "test_data_EN14825")]
        #[validate]
        test_data_en14825: Vec<HeatPumpTestDatum>,

        /// Time constant for on/off operation (unit: hours)
        #[validate(exclusive_minimum = 0.)]
        time_constant_onoff_operation: f64,

        /// Time delay before backup operation (unit: hours)
        #[validate(minimum = 0.)]
        time_delay_backup: Option<f64>,

        /// Whether variable flow temperature control was used during testing
        var_flow_temp_ctrl_during_test: bool,
    },
    Boiler {
        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// References a key in $.EnergySupply for auxiliary electrical power
        #[serde(rename = "EnergySupply_aux")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply_aux: ArcStr,

        #[validate(exclusive_minimum = 0.)]
        rated_power: f64,

        /// Boiler efficiency at full load, on a gross calorific value basis (dimensionless, greater
        /// than 0 and no more than 1). Bounded at 1 rather than given the part-load tolerance,
        /// because published full-load figures sit well below the ceiling; the tighter bound also
        /// catches a full-load and part-load pair entered the wrong way round.
        #[validate(exclusive_minimum = 0.)]
        #[validate(maximum = 1.)]
        efficiency_full_load: f64,

        /// Boiler efficiency at part load, on a gross calorific value basis (dimensionless, greater
        /// than 0 and no more than 1.03). Efficiency on a gross basis cannot physically exceed 1,
        /// because the gross calorific value accounts for the latent heat of the water vapour in
        /// the flue gas. A figure converted from net-basis test data can still land marginally
        /// above 1 through test tolerance and rounding, so a small margin is accepted. Enter the
        /// published figure rather than clipping it to 1: the high value correction caps the
        /// corrected efficiency at a fuel-dependent ceiling reached at or just above a gross
        /// efficiency of 1, so a figure above 1 raises the modelled efficiency by less than 0.001
        /// and not at all beyond that point.
        #[validate(exclusive_minimum = 0.)]
        #[validate(maximum = 1.03)]
        efficiency_part_load: f64,

        /// Location of the boiler (internal or external to the building)
        boiler_location: HeatSourceLocation,

        /// Modulation load ratio (dimensionless, 0-1)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        modulation_load: f64,

        /// Electrical power consumption of circulation pump (unit: kW)
        #[validate(minimum = 0.)]
        electricity_circ_pump: f64,

        /// Electrical power consumption at full load (unit: kW)
        #[validate(minimum = 0.)]
        electricity_full_load: f64,

        /// Electrical power consumption at part load (unit: kW)
        #[validate(minimum = 0.)]
        electricity_part_load: f64,

        /// Electrical power consumption in standby mode (unit: kW)
        #[validate(minimum = 0.)]
        electricity_standby: f64,

        /// The boiler type, either condensing or non-condensing
        #[serde(default)]
        boiler_type: BoilerType,

        /// The pilot light properties of the boiler, if any is modelled
        pilot_light: Option<BoilerPilotLight>,
    },
    HeatBattery {
        #[serde(flatten)]
        #[validate]
        battery: HeatBattery,
    },
    #[serde(rename = "HIU")]
    Hiu {
        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// Maximum power output of the HIU (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        power_max: f64,

        /// Daily heat losses from the HIU (unit: kWh/day)
        #[serde(rename = "HIU_daily_loss")]
        #[validate(exclusive_minimum = 0.)]
        hiu_daily_loss: f64,

        /// Heat losses from building-level distribution pipework (unit: W)
        #[validate(minimum = 0.)]
        building_level_distribution_losses: f64,

        /// Power consumption of heating circulation pump (unit: kW)
        #[validate(minimum = 0.)]
        power_circ_pump: Option<f64>,

        /// Power consumption of auxiliary electrical usage (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        power_aux: Option<f64>,
    },
    DirectElectricBoiler {
        /// References a key (e.g., 'mains elec') in $.EnergySupply
        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// Electrical power consumption of circulation pump (unit: kW)
        #[validate(minimum = 0.)]
        electricity_circ_pump: f64,

        /// Electrical power consumption in standby mode (unit: kW)
        #[validate(minimum = 0.)]
        electricity_standby: f64,

        /// Rated power output of the boiler (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        rated_power: f64,
    },
}

const fn default_power_heating_circ_pump() -> f64 {
    0.
}

fn validate_boxed_in_option<T: Validate>(
    value: &Option<Box<T>>,
) -> Result<(), serde_valid::validation::Error> {
    if let Some(boxed) = value.as_ref().map(|v| v.as_ref()) {
        boxed
            .validate()
            .map_err(|e| serde_valid::validation::Error::Custom(format!("Validation error: {e}")))
    } else {
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct BoilerPilotLight {
    /// Power consumption of the pilot light (unit: kW)
    #[validate(minimum = 0.)]
    pub(crate) power: f64,

    /// Proportion of pilot light demand turned into heat gains (dimensionless, 0-1)
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) gains_fraction: Option<f64>,
}

#[derive(Copy, Clone, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "kebab-case")]
pub enum BoilerType {
    #[default]
    Condensing,
    NonCondensing,
}

impl From<&HeatPumpBoiler> for HeatSourceWetDetails {
    fn from(value: &HeatPumpBoiler) -> Self {
        HeatSourceWetDetails::Boiler {
            energy_supply: value.energy_supply.clone(),
            energy_supply_aux: value.energy_supply_aux.clone(),
            rated_power: value.rated_power,
            efficiency_full_load: value.efficiency_full_load,
            efficiency_part_load: value.efficiency_part_load,
            boiler_location: value.boiler_location,
            modulation_load: value.modulation_load,
            electricity_circ_pump: value.electricity_circ_pump,
            electricity_part_load: value.electricity_part_load,
            electricity_full_load: value.electricity_full_load,
            electricity_standby: value.electricity_standby,
            boiler_type: value.boiler_type,
            pilot_light: value.pilot_light,
        }
    }
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum HeatPumpSourceType {
    Ground,
    OutsideAir,
    ExhaustAirMEV,
    ExhaustAirMVHR,
    ExhaustAirMixed,
    WaterGround,
    WaterSurface,
    HeatNetwork,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum HeatPumpSinkType {
    Water,
    Air,
    Glycol25,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum HeatPumpBackupControlType {
    None,
    TopUp,
    Substitute,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct HeatPumpBufferTank {
    /// Standing heat loss (unit: kWh/day)
    #[validate(exclusive_minimum = 0.)]
    pub daily_losses: f64,

    /// Volume of the buffer tank (unit: litre)
    #[validate(exclusive_minimum = 0.)]
    pub volume: f64,

    /// Flow rate of the buffer tank - emitters loop (unit: l/min)
    #[validate(exclusive_minimum = 0.)]
    pub pump_fixed_flow_rate: f64,

    /// Pump power of the buffer tank - emitters loop (unit: W)
    #[validate(exclusive_minimum = 0.)]
    pub pump_power_at_flow_rate: f64,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Validate, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct HeatPumpTestDatum {
    /// Air flow rate through the heat pump for the test condition (unit: m³/h)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) air_flow_rate: Option<f64>,

    /// Heat output capacity at this test condition (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) capacity: f64,

    /// Coefficient of performance at this test condition (dimensionless)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) cop: f64,

    /// Design flow temperature for the heating system (unit: Celsius)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) design_flow_temp: f64,

    /// Ratio of external air to recirculated air for exhaust air heat pumps (dimensionless)
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) eahp_mixed_ext_air_ratio: Option<f64>,

    /// Heat pump outlet temperature for the test condition (unit: Celsius)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) temp_outlet: f64,

    /// Heat pump source temperature for the test condition (unit: Celsius)
    #[validate(minimum = -273.15)]
    pub(crate) temp_source: f64,

    /// Ambient air temperature for the test condition (unit: Celsius)
    #[validate(minimum = -273.15)]
    pub(crate) temp_test: f64,

    pub(crate) test_letter: TestLetter,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct HeatPumpBoiler {
    /// The boiler type, either condensing or non-condensing
    #[serde(default)]
    pub(crate) boiler_type: BoilerType,

    /// The pilot light properties of the boiler, if any is modelled
    pub(crate) pilot_light: Option<BoilerPilotLight>,

    #[serde(rename = "EnergySupply")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply: ArcStr,

    /// References a key in $.EnergySupply for auxiliary electrical power
    #[serde(rename = "EnergySupply_aux")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply_aux: ArcStr,

    /// Rated power output of the boiler (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    rated_power: f64,

    /// Boiler efficiency at full load (dimensionless, 0-1)
    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 1.)]
    efficiency_full_load: f64,

    /// Boiler efficiency at part load (dimensionless, 0-1)
    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 1.03)]
    efficiency_part_load: f64,

    /// Location of the boiler (internal or external to the building)
    boiler_location: HeatSourceLocation,

    /// Modulation load ratio (dimensionless, 0-1)
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    modulation_load: f64,

    /// Electrical power consumption of circulation pump (unit: kW)
    #[validate(minimum = 0.)]
    electricity_circ_pump: f64,

    /// Electrical power consumption at part load (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    electricity_part_load: f64,

    /// Electrical power consumption at full load (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    electricity_full_load: f64,

    /// Electrical power consumption in standby mode (unit: kW)
    #[validate(minimum = 0.)]
    electricity_standby: f64,

    #[validate]
    pub(crate) cost_schedule_hybrid: Option<BoilerCostScheduleHybrid>,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub(crate) struct BoilerCostScheduleHybrid {
    /// Cost data for the fuel used by the hybrid system's boiler (can be any units, typically p/kWh,
    /// as long as they are consistent across input fields
    pub(crate) cost_schedule_boiler: NumericSchedule,

    /// Cost data for the fuel used by the hybrid system's
    /// heat pump (can be any units, typically p/kWh, as long as they are consistent
    /// across input fields)"
    pub(crate) cost_schedule_hp: NumericSchedule,

    /// Day on which the cost data series begins
    #[validate(minimum = 0)]
    #[validate(maximum = 365)]
    pub(crate) cost_schedule_start_day: u32,

    /// Time step of the cost data series
    pub(crate) cost_schedule_time_series_step: f64,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum HeatSourceLocation {
    #[serde(rename = "internal")]
    Internal,
    #[serde(rename = "external")]
    External,
}

/// Unit for interpreting control schedule setpoints on a heat battery.
#[derive(Clone, Copy, Debug, PartialEq, Validate, Serialize, Deserialize, Default)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum ScheduleUnit {
    #[default]
    #[serde(rename = "soc")]
    StateOfCharge,
    #[serde(rename = "temperature")]
    Temperature,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "type")]
pub enum HeatBatteryPcmChargingSource {
    /// Electric charging source for a PCM heat battery.
    /// Represents a direct electric element that charges the battery at a fixed
    /// rated power, controlled by a RangeTimeControl with hysteresis thresholds.
    #[serde(rename = "DirectElectric")]
    Electric {
        /// Rated charging power (kW)
        #[validate(exclusive_minimum = 0.)]
        rated_charge_power: f64,

        /// Reference to RangeTimeControl for hysteresis and time scheduling.
        /// The lower setpoint triggers charging start, the upper setpoint triggers
        /// stop. Setpoint units are determined by the schedule_unit field.
        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,

        /// Unit for the control schedule setpoints.
        /// `soc`: values are state-of-charge fractions (0–1).
        /// `temperature`: values are temperatures in °C, converted to SOC
        /// internally using the battery's energy calculation.
        #[serde(default)]
        schedule_unit: ScheduleUnit,
    },
    /// Hydronic (wet heat source) charging source for a PCM heat battery.
    ///
    /// Represents a wet heat source (e.g. heat pump, solar thermal) that charges the
    /// battery via a heat exchanger, controlled by a RangeTimeControl with hysteresis.
    #[serde(rename = "HeatSourceWet")]
    Hydronic {
        /// Reference to a HeatSourceWet object (e.g. heat pump) in $.HeatSourceWet
        /// that provides heat for charging
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        name: ArcStr,

        /// Maximum flow temperature the heat source should provide when charging (°C).
        /// This limits the request temperature to the heat source, reflecting the
        /// operating constraints of the charging circuit (pipe ratings, heat
        /// exchanger design limits).
        temp_flow_limit_upper: f64,

        /// Reference to RangeTimeControl for hysteresis and time scheduling.
        /// The lower setpoint triggers charging start, the upper setpoint triggers
        /// stop. Setpoint units are determined by the schedule_unit field.
        #[serde(rename = "Control")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control: ArcStr,

        /// Flow rate through the heat battery heat exchanger during hydronic
        /// charging (unit: litre/minute). May differ from the battery's main
        /// flow_rate_l_per_min if the charging and discharging circuits have
        /// different pipework or pump characteristics.
        #[validate(exclusive_minimum = 0.)]
        flow_rate_charging_l_per_min: f64,

        /// Heat exchanger coefficient A for the hydronic charging circuit.
        /// May differ from the battery's main A if charging and discharging
        /// use different heat exchangers.
        #[serde(rename = "A")]
        a: f64,

        /// Heat exchanger coefficient B for the hydronic charging circuit.
        /// May differ from the battery's main B if charging and discharging
        /// use different heat exchangers.
        #[serde(rename = "B")]
        b: f64,

        /// Velocity in heat exchanger tube at 1 litre/minute for the
        /// hydronic charging circuit (unit: m/s).
        #[serde(rename = "velocity_in_HEX_tube_at_1_l_per_min_m_per_s")]
        #[validate(exclusive_minimum = 0.)]
        velocity_in_hex_tube_at_1_l_per_min_m_per_s: f64,

        /// Inlet diameter of the heat exchanger tubes for the hydronic
        /// charging circuit (unit: mm).
        #[validate(exclusive_minimum = 0.)]
        inlet_diameter_mm: f64,

        /// Unit for the control schedule setpoints.
        /// 'soc': values are state-of-charge fractions (0–1).
        /// 'temperature': values are temperatures in °C, converted to SOC
        /// internally using the battery's energy calculation.
        /// When 'temperature' is used, setpoints generally should not exceed
        /// the flow temperature of the hydronic system.
        #[serde(default)]
        schedule_unit: ScheduleUnit,
    },
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
#[skip_serializing_none]
pub enum PcmBatteryChargingConfiguration {
    /// ControlCharge charging fields (mutually exclusive with HeatSource)
    ChargeControl {
        /// Reference to a ControlCharge target in $.Control for temperature-based charge control.
        /// Required when HeatSource is absent.
        #[serde(rename = "ControlCharge")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_charge: ArcStr,

        /// Rated charging power (unit: kW). Required when HeatSource is absent.
        #[validate(exclusive_minimum = 0.)]
        rated_charge_power: f64,

        /// Minimum useful temperature (°C) used as the SOC=0 reference.
        /// This is the temperature at which the battery is considered fully
        /// discharged for SOC calculation purposes. Required when using
        /// the HeatSource dict configuration (not this variant!)
        temp_min_useful: Option<f64>,
    },
    /// HeatSource charging fields (mutually exclusive with ControlCharge)
    RangeControl {
        /// Dict of named charging sources (electric and/or hydronic).
        /// Each source has its own RangeTimeControl for hysteresis,
        /// with setpoint units determined by the source's schedule_unit field.
        /// Mutually exclusive with ControlCharge/rated_charge_power.
        #[serde(rename = "HeatSource")]
        #[validate(custom = validate_map)]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
        heat_source: IndexMap<ArcStr, HeatBatteryPcmChargingSource>,

        /// Minimum useful temperature (°C) used as the SOC=0 reference.
        /// This is the temperature at which the battery is considered fully
        /// discharged for SOC calculation purposes. Required when using
        /// the HeatSource dict configuration (as in here!)
        temp_min_useful: f64,

        /// Primary pipework between hydronic heat source and the heat battery.
        /// Used to calculate pipework heat losses during hydronic charging.
        #[validate]
        primary_pipework: Option<Vec<WaterPipework>>,
    },
}

impl PcmBatteryChargingConfiguration {
    pub(crate) fn temp_min_useful(&self) -> Option<f64> {
        match self {
            PcmBatteryChargingConfiguration::ChargeControl {
                temp_min_useful, ..
            } => *temp_min_useful,
            PcmBatteryChargingConfiguration::RangeControl {
                temp_min_useful, ..
            } => Some(*temp_min_useful),
        }
    }
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "battery_type")]
pub enum HeatBattery {
    /// PCM (Phase Change Material) Heat Battery.
    ///
    /// Charging can be configured in two mutually exclusive ways:
    /// - ControlCharge + rated_charge_power: temperature-based charge control
    /// - HeatSource dict: per-source charging with individual RangeTimeControl hysteresis
    #[serde(rename = "pcm")]
    Pcm {
        /// Heat battery parameter A (dimensionless)
        #[serde(rename = "A")]
        a: f64,

        /// Heat battery parameter B (dimensionless)
        #[serde(rename = "B")]
        b: f64,

        /// Inlet diameter of capillary tubes (unit: mm)
        #[validate(exclusive_minimum = 0.)]
        inlet_diameter_mm: f64,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        /// Electrical power consumption of circulation pump (unit: kW)
        #[validate(minimum = 0.)]
        electricity_circ_pump: f64,

        /// Electrical power consumption in standby mode (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        electricity_standby: f64,

        /// Flow rate through the heat battery (unit: litre/minute)
        #[validate(exclusive_minimum = 0.)]
        flow_rate_l_per_min: f64,

        /// Heat capacity of storage above phase transition (unit: kJ/K)
        #[serde(rename = "heat_storage_kJ_per_K_above_Phase_transition")]
        #[validate(exclusive_minimum = 0.)]
        heat_storage_kj_per_k_above_phase_transition: f64,

        /// Heat capacity of storage below phase transition (unit: kJ/K)
        #[serde(rename = "heat_storage_kJ_per_K_below_Phase_transition")]
        #[validate(exclusive_minimum = 0.)]
        heat_storage_kj_per_k_below_phase_transition: f64,

        /// Heat capacity of storage during phase transition (unit: kJ/K)
        #[serde(rename = "heat_storage_kJ_per_K_during_Phase_transition")]
        #[validate(exclusive_minimum = 0.)]
        heat_storage_kj_per_k_during_phase_transition: f64,

        /// Maximum rated heat losses (unit: kW)
        #[validate(exclusive_minimum = 0.)]
        max_rated_losses: f64,

        /// Maximum operating temperature (unit: ˚C)
        #[validate(minimum = -273.15)]
        max_temperature: f64,

        /// Number of heat battery units
        #[validate(minimum = 1)]
        number_of_units: usize,

        /// Upper temperature limit for phase transition (unit: ˚C)
        #[validate(minimum = -273.15)]
        phase_transition_temperature_upper: f64,

        /// Lower temperature limit for phase transition (unit: ˚C)
        #[validate(minimum = -273.15)]
        phase_transition_temperature_lower: f64,

        /// Whether the heat battery can charge and discharge simultaneously
        simultaneous_charging_and_discharging: bool,

        /// Velocity in heat exchanger tube at 1 litre/minute flow rate (unit: m/s)
        #[serde(rename = "velocity_in_HEX_tube_at_1_l_per_min_m_per_s")]
        #[validate(exclusive_minimum = 0.)]
        velocity_in_hex_tube_at_1_l_per_min_m_per_s: f64,

        /// Initial temperature of the PCM heat battery at the start of simulation (unit: ˚C)
        #[validate(minimum = -273.15)]
        temp_init: f64,

        #[serde(flatten)]
        #[validate]
        charging_config: PcmBatteryChargingConfiguration,
    },
    #[serde(rename = "dry_core")]
    DryCore {
        #[serde(rename = "ControlCharge")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        control_charge: ArcStr,

        #[serde(rename = "EnergySupply")]
        #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
        energy_supply: ArcStr,

        electricity_circ_pump: f64,

        electricity_standby: f64,

        /// Charging power (kW)
        pwr_in: f64,

        /// State of charge at initialisation of dry core heat storage (ratio)
        #[validate(minimum = 0.)]
        #[validate(maximum = 1.)]
        state_of_charge_init: f64,

        /// Rated instantaneous power output (kW)
        rated_power_instant: f64,

        heat_storage_capacity: f64,

        #[validate(minimum = 1)]
        number_of_units: usize,

        /// Lookup table for minimum output based on charge level
        dry_core_min_output: Vec<[f64; 2]>,

        /// Lookup table for maximum output based on charge level
        dry_core_max_output: Vec<[f64; 2]>,

        /// Fan power (W)
        #[serde(rename = "fan_pwr")]
        fan_power: f64,
    },
}

fn validate_backup_configuration(
    data: &HeatSourceWetDetails,
) -> Result<(), serde_valid::validation::Error> {
    let (boiler, power_max_backup, backup_ctrl_type, time_delay_backup) =
        if let HeatSourceWetDetails::HeatPump {
            boiler,
            power_max_backup,
            backup_control_type,
            time_delay_backup,
            ..
        } = data
        {
            (
                boiler,
                power_max_backup,
                backup_control_type,
                time_delay_backup,
            )
        } else {
            return Ok(());
        };

    if boiler.is_some() && power_max_backup.is_some() {
        return custom_validation_error("power_max_backup and boiler can not both be set.");
    }
    if matches!(backup_ctrl_type, HeatPumpBackupControlType::None) {
        if boiler.is_some() {
            return custom_validation_error("boiler can not be set if backup_ctrl_type is 'None'.");
        }
        if power_max_backup.is_some() {
            return custom_validation_error(
                "power_max_backup can not be set if backup_ctrl_type is 'None'.",
            );
        }
    } else {
        if time_delay_backup.is_none() {
            return custom_validation_error(
                "time_delay_backup is required if backup_ctrl_type is set.",
            );
        }
        if boiler.is_none() && power_max_backup.is_none() {
            return custom_validation_error(
                "Either power_max_backup or boiler is required if backup_ctrl_type is set.",
            );
        }
    }

    Ok(())
}

pub type WasteWaterHeatRecovery = IndexMap<ArcStr, WasteWaterHeatRecoveryDetails>;

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
#[validate(custom = validate_at_least_one_efficiency_set)]
#[validate(custom = validate_flow_rates_and_efficiencies_length)]
pub struct WasteWaterHeatRecoveryDetails {
    #[serde(rename = "type")]
    #[cfg_attr(feature = "fuzzing", arbitrary(value = MustBe!("WWHRS_Instantaneous")))]
    _type: MustBe!("WWHRS_Instantaneous"),

    #[serde(rename = "ColdWaterSource")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub cold_water_source: ArcStr,

    /// Test flow rates in litres per minute (e.g., [5., 7., 9., 11., 13.])
    #[validate(custom = validate_all_items_at_least_zero)]
    pub flow_rates: Vec<f64>,

    /// Measured efficiencies for System A at the test flow rates
    #[validate(custom = validate_all_items_in_option_valid_system_efficiency)]
    pub system_a_efficiencies: Option<Vec<f64>>,

    /// Utilisation factor for System A
    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 1.)]
    pub system_a_utilisation_factor: Option<f64>,

    /// Measured efficiencies for System B (optional, uses system_b_efficiency_factor if not provided)
    #[validate(custom = validate_all_items_in_option_valid_system_efficiency)]
    pub system_b_efficiencies: Option<Vec<f64>>,

    /// Utilisation factor for System B. Required when using either system_b_efficiencies (pre-corrected data) or when converting system_a_efficiencies to System B (used with system_b_efficiency_factor).
    #[validate(exclusive_minimum = 0.)]
    #[validate(maximum = 1.)]
    pub system_b_utilisation_factor: Option<f64>,

    /// Measured efficiencies for System C (optional, uses system_c_efficiency_factor if not provided)
    #[validate(custom = validate_all_items_in_option_valid_system_efficiency)]
    pub system_c_efficiencies: Option<Vec<f64>>,

    /// Utilisation factor for System C. Required when using either system_c_efficiencies (pre-corrected data) or when converting system_a_efficiencies to System C (used with system_c_efficiency_factor).
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub system_c_utilisation_factor: Option<f64>,

    /// Reduction factor for converting System A efficiency data to System B (default 0.81). Only used when system_b_efficiencies is not provided.
    #[serde(default = "default_system_b_efficiency_factor")]
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub system_b_efficiency_factor: f64,

    /// Reduction factor for converting System A efficiency data to System C (default 0.88). Only used when system_c_efficiencies is not provided.
    #[serde(default = "default_system_c_efficiency_factor")]
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub system_c_efficiency_factor: f64,
}

pub(crate) const DEFAULT_SYSTEM_B_EFFICIENCY_FACTOR: f64 = 0.81;
pub(crate) const DEFAULT_SYSTEM_C_EFFICIENCY_FACTOR: f64 = 0.88;

const fn default_system_b_efficiency_factor() -> f64 {
    DEFAULT_SYSTEM_B_EFFICIENCY_FACTOR
}

const fn default_system_c_efficiency_factor() -> f64 {
    DEFAULT_SYSTEM_C_EFFICIENCY_FACTOR
}

fn validate_at_least_one_efficiency_set(
    data: &WasteWaterHeatRecoveryDetails,
) -> Result<(), serde_valid::validation::Error> {
    if let WasteWaterHeatRecoveryDetails {
        system_a_efficiencies: None,
        system_b_efficiencies: None,
        system_c_efficiencies: None,
        ..
    } = data
    {
        return custom_validation_error("At least one efficiency dataset must be provided: system_a_efficiencies, system_b_efficiencies, or system_c_efficiencies");
    }

    Ok(())
}

fn validate_flow_rates_and_efficiencies_length(
    data: &WasteWaterHeatRecoveryDetails,
) -> Result<(), serde_valid::validation::Error> {
    // Validate system A
    if data
        .system_a_efficiencies
        .as_ref()
        .is_some_and(|efficiencies| data.flow_rates.len() != efficiencies.len())
    {
        return custom_validation_error(
            "flow_rates and system_a_efficiencies must have the same length",
        );
    }

    // Validate system B if provided
    if data
        .system_b_efficiencies
        .as_ref()
        .is_some_and(|efficiencies| data.flow_rates.len() != efficiencies.len())
    {
        return custom_validation_error(
            "flow_rates and system_b_efficiencies must have the same length",
        );
    }

    // Validate system C if provided
    if data
        .system_c_efficiencies
        .as_ref()
        .is_some_and(|efficiencies| data.flow_rates.len() != efficiencies.len())
    {
        return custom_validation_error(
            "flow_rates and system_c_efficiencies must have the same length",
        );
    }

    Ok(())
}

fn validate_all_items_in_option_valid_system_efficiency(
    items: &Option<Vec<f64>>,
) -> Result<(), serde_valid::validation::Error> {
    if items
        .iter()
        .flatten()
        .all(|&item| item > 0. && item <= 100.)
    {
        Ok(())
    } else {
        custom_validation_error(
            "All items must be a number representing a valid efficiency for a WWHRS system",
        )
    }
}

fn custom_validation_error<T: Into<String>>(
    message: T,
) -> Result<(), serde_valid::validation::Error> {
    Err(serde_valid::validation::Error::Custom(message.into()))
}

pub(crate) type OnSiteGeneration = IndexMap<ArcStr, PhotovoltaicInputs>;

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(untagged)]
pub(crate) enum PhotovoltaicInputs {
    DeprecatedStyle(#[validate] PhotovoltaicSystem),
    WithPanels(#[validate] PhotovoltaicSystemWithPanels),
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) struct PhotovoltaicPanel {
    /// Peak power; represents the electrical power of a photovoltaic system
    /// with a given area for a solar irradiance of 1 kW/m² on this surface (at 25 degrees)
    /// (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) peak_power: f64,

    pub(crate) ventilation_strategy: PhotovoltaicVentilationStrategy,

    /// The tilt angle (inclination) of the PV panel from horizontal, measured upwards facing, 0 to 90 (unit: ˚)
    #[validate(minimum = 0.)]
    #[validate(maximum = 90.)]
    pub(crate) pitch: f64,

    #[validate]
    pub(crate) orientation360: Orientation360,

    /// The distance between the ground and the lowest edge of the PV array (unit: m)
    #[validate(minimum = 0.)]
    pub(crate) base_height: f64,

    /// Height of the PV array (unit: m)
    pub(crate) height: f64,

    /// Width of the PV panel (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) width: f64,

    #[validate]
    pub(crate) shading: Vec<WindowShading>,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) struct PhotovoltaicSystemWithPanels {
    #[serde(rename = "type")]
    #[cfg_attr(feature = "fuzzing", arbitrary(value = MustBe!("PhotovoltaicSystem")))]
    _type: MustBe!("PhotovoltaicSystem"),

    #[serde(rename = "EnergySupply")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply: ArcStr,

    /// Whether the inverter is considered inside the building
    pub(crate) inverter_is_inside: bool,

    /// Peak power; represents the peak electrical AC power output from the inverter (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) inverter_peak_power_ac: f64,

    /// Peak power; represents the peak electrical DC power input to the inverter (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) inverter_peak_power_dc: f64,

    pub(crate) inverter_type: InverterType,

    #[validate(min_items = 1)]
    pub(crate) panels: Vec<PhotovoltaicPanel>,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct PhotovoltaicSystem {
    #[serde(rename = "type")]
    #[cfg_attr(feature = "fuzzing", arbitrary(value = MustBe!("PhotovoltaicSystem")))]
    _type: MustBe!("PhotovoltaicSystem"),

    /// Peak power; represents the electrical power of a photovoltaic system with a given area for a solar irradiance of 1 kW/m² on this surface (at 25 degrees) (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) peak_power: f64,

    pub(crate) ventilation_strategy: PhotovoltaicVentilationStrategy,

    /// The tilt angle (inclination) of the PV panel from horizontal, measured upwards facing, 0 to 90 (unit: ˚)
    #[validate(minimum = 0.)]
    #[validate(maximum = 90.)]
    pub(crate) pitch: f64,

    #[validate]
    pub(crate) orientation360: Orientation360,

    /// The distance between the ground and the lowest edge of the PV array (unit: m)
    #[validate(minimum = 0.)]
    pub(crate) base_height: f64,

    /// Height of the PV array (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) height: f64,

    /// Width of the PV panel (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) width: f64,

    #[serde(rename = "EnergySupply")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply: ArcStr,

    pub(crate) shading: Vec<WindowShading>,

    /// Peak power; represents the peak electrical AC power output from the inverter (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) inverter_peak_power_ac: f64,

    /// Peak power; represents the peak electrical DC power input to the inverter (unit: kW)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) inverter_peak_power_dc: f64,

    /// Whether the inverter is considered inside the building
    pub(crate) inverter_is_inside: bool,

    pub(crate) inverter_type: InverterType,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum PhotovoltaicVentilationStrategy {
    #[serde(rename = "unventilated")]
    Unventilated,

    #[serde(rename = "moderately_ventilated")]
    ModeratelyVentilated,

    #[serde(rename = "strongly_or_forced_ventilated")]
    StronglyOrForcedVentilated,

    #[serde(rename = "rear_surface_free")]
    RearSurfaceFree,
}

#[derive(Copy, Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub(crate) enum InverterType {
    OptimisedInverter,
    StringInverter,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct WindowOpeningForCooling {
    pub equivalent_area: f64,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub struct General {
    pub storeys_in_building: usize,

    pub storey_of_dwelling: Option<usize>,

    pub build_type: BuildType,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum BuildType {
    #[serde(rename = "house")]
    House,

    #[serde(rename = "flat")]
    Flat,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct InfiltrationVentilation {
    #[serde(rename = "Control_WindowAdjust")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) control_window_adjust: Option<ArcStr>,

    /// List of the required inputs for Leaks
    #[serde(rename = "Leaks")]
    pub(crate) leaks: VentilationLeaks,

    /// Provides details about available mechanical ventilation systems
    #[serde(rename = "MechanicalVentilation", default)]
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) mechanical_ventilation: IndexMap<ArcStr, MechanicalVentilation>,

    /// Provides details about available non-mechanical ventilation systems
    #[serde(rename = "Vents")]
    #[validate(custom = validate_map)]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) vents: IndexMap<ArcStr, Vent>,

    /// Maximum ACH (Air Changes per Hour) limit
    #[validate(minimum = 0.)]
    pub(crate) ach_max_static_calcs: Option<f64>,

    /// Minimum ACH (Air Changes per Hour) limit
    #[validate(minimum = 0.)]
    pub(crate) ach_min_static_calcs: Option<f64>,

    /// Altitude of dwelling above sea level (unit: m)
    pub(crate) altitude: f64,

    pub(crate) cross_vent_possible: bool,

    /// Indicates the exposure to wind of an air flow path on a facade (can can be open, normal and shielded)
    pub(crate) shield_class: VentilationShieldClass,

    pub(crate) terrain_class: TerrainClass,

    /// Base height of the ventilation zone relative to ground (m)
    pub(crate) ventilation_zone_base_height: f64,

    /// Initial vent position, 0 = vents closed and 1 = vents fully open
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) vent_opening_ratio_init: Option<f64>,

    #[serde(flatten)]
    pub(crate) vent_adjust_controls: VentAdjustControlReferences,
}

impl InfiltrationVentilation {
    pub fn mechanical_ventilation(&self) -> &IndexMap<ArcStr, MechanicalVentilation> {
        &self.mechanical_ventilation
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum VentilationShieldClass {
    Open,
    Normal,
    Shielded,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum TerrainClass {
    OpenWater,
    OpenField,
    Suburban,
    Urban,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct Vent {
    /// Mid height of air flow path relative to ventilation zone (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) mid_height_air_flow_path: f64,

    /// Equivalent area of a vent (unit: cm2)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) area_cm2: f64,

    /// Reference pressure difference for an air terminal device (unit: Pa)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) pressure_difference_ref: f64,

    #[validate]
    pub(crate) orientation360: Orientation360,

    /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚
    #[validate(minimum = 0.)]
    #[validate(maximum = 180.)]
    pub(crate) pitch: f64,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub(crate) struct VentilationLeaks {
    /// Height of ventilation zone (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) ventilation_zone_height: f64,

    /// Reference pressure difference (unit: Pa)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) test_pressure: f64,

    /// Flow rate through (unit: m³/h.m²)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) test_result: f64,

    /// Reference area of the envelope airtightness index
    #[validate(exclusive_minimum = 0.)]
    pub(crate) env_area: f64,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct MechanicalVentilation {
    /// Supply air flow rate control
    #[serde(rename = "sup_air_flw_ctrl", default)]
    pub(crate) supply_air_flow_rate_control: SupplyAirFlowRateControlType,

    /// Supply air temperature control
    #[serde(rename = "sup_air_temp_ctrl", default)]
    pub(crate) supply_air_temperature_control_type: SupplyAirTemperatureControlType,

    /// MVHR efficiency
    #[serde(rename = "mvhr_eff")]
    #[validate(minimum = 0.)]
    #[validate(maximum = 1.)]
    pub(crate) mvhr_efficiency: Option<f64>,

    /// Location of the MVHR unit (inside or outside the thermal envelope)
    pub(crate) mvhr_location: Option<MVHRLocation>,

    #[serde(rename = "Control")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) control: Option<ArcStr>,

    /// Specific fan power, inclusive of any in use factors (unit: W/l/s)
    #[serde(rename = "SFP")]
    #[validate(exclusive_minimum = 0.)]
    pub(crate) sfp: f64,

    /// Adjustment factor to be applied to SFP to account for e.g. type of ducting. Typical range 1 - 2.5
    #[serde(default = "default_sfp_in_use_factor", rename = "SFP_in_use_factor")]
    #[validate(minimum = 1.)]
    pub(crate) sfp_in_use_factor: f64,

    #[serde(rename = "EnergySupply")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::placeholder_reference))]
    pub(crate) energy_supply: ArcStr,

    /// (unit: m³/hour)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) design_outdoor_air_flow_rate: f64,

    /// List of ductworks installed in this ventilation system
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub(crate) ductwork: Vec<MechanicalVentilationDuctwork>,

    #[serde(flatten)]
    #[validate]
    pub(crate) vent_data: MechVentData,
}

const fn default_sfp_in_use_factor() -> f64 {
    1.
}

/// Enum to encapsulate the data provided with the different types of vent.
// NB. This type replaces the upstream MechVentType, which is reflected in the variants here.
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(tag = "vent_type")]
pub enum MechVentData {
    #[serde(rename = "MVHR")]
    Mvhr {
        position_intake: MechanicalVentilationPosition,

        position_exhaust: MechanicalVentilationPosition,
    },
    #[serde(rename = "Intermittent MEV")]
    IntermittentMev {
        #[serde(flatten, deserialize_with = "deserialize_maybe_nested_position")]
        position_exhaust: MechanicalVentilationPosition,

        /// Air leakage through an intermittent extract fan while it is stopped.
        /// Required for an intermittent MEV system and accepted for no other, since a continuously
        /// running fan is never stopped
        #[validate]
        leakage_when_stopped: MechanicalVentilationLeakageWhenStopped,
    },
    #[serde(rename = "Centralised continuous MEV")]
    CentralisedContinuousMev {
        #[serde(flatten, deserialize_with = "deserialize_maybe_nested_position")]
        position_exhaust: MechanicalVentilationPosition,
    },
    #[serde(rename = "Decentralised continuous MEV")]
    DecentralisedContinuousMev {
        #[serde(flatten, deserialize_with = "deserialize_maybe_nested_position")]
        position_exhaust: MechanicalVentilationPosition,
    },
    #[serde(rename = "Positive input ventilation")]
    PositiveInputVentilation {
        #[serde(flatten, deserialize_with = "deserialize_maybe_nested_position")]
        position_intake: MechanicalVentilationPosition,
    },
}

// this macro allows for position_exhaust fields to either be nested under that field in the JSON,
// or to be found at the root level, and to deserialise to an identical representation either way
serde_with::flattened_maybe!(deserialize_maybe_nested_position, "position_exhaust");

impl MechVentData {
    /// Check if this ventilation type is a balanced system (both supply and extract).
    fn is_balanced(&self) -> bool {
        matches!(self, Self::Mvhr { .. })
    }

    /// Check if this ventilation type is an extract-only system.
    fn is_extract_only(&self) -> bool {
        matches!(
            self,
            Self::IntermittentMev { .. }
                | Self::CentralisedContinuousMev { .. }
                | Self::DecentralisedContinuousMev { .. }
        )
    }

    /// Check if this ventilation type is a supply-only system.
    fn is_supply_only(&self) -> bool {
        matches!(self, Self::PositiveInputVentilation { .. })
    }

    /// Check if this ventilation type includes supply air.
    fn has_supply(&self) -> bool {
        self.is_balanced() || self.is_supply_only()
    }

    /// Check if this ventilation type includes extract air.
    fn has_extract(&self) -> bool {
        self.is_balanced() || self.is_extract_only()
    }

    /// Check if this ventilation type operates continuously.
    fn is_continuous(&self) -> bool {
        matches!(
            self,
            Self::CentralisedContinuousMev { .. }
                | Self::DecentralisedContinuousMev { .. }
                | Self::Mvhr { .. }
                | Self::PositiveInputVentilation { .. }
        )
    }

    /// Check if this ventilation type operates intermittently.
    fn is_intermittent(&self) -> bool {
        matches!(self, Self::IntermittentMev { .. })
    }

    fn vent_type(&self) -> &'static str {
        match self {
            Self::Mvhr { .. } => "MVHR",
            Self::IntermittentMev { .. } => "Intermittent MEV",
            Self::CentralisedContinuousMev { .. } => "Centralised continuous MEV",
            Self::DecentralisedContinuousMev { .. } => "Decentralised continuous MEV",
            Self::PositiveInputVentilation { .. } => "Positive input ventilation",
        }
    }

    pub(crate) fn position_exhaust(&self) -> Option<(Orientation360, f64, f64)> {
        match self {
            Self::Mvhr {
                position_exhaust, ..
            }
            | Self::IntermittentMev {
                position_exhaust, ..
            }
            | Self::CentralisedContinuousMev {
                position_exhaust, ..
            }
            | Self::DecentralisedContinuousMev {
                position_exhaust, ..
            } => {
                let MechanicalVentilationPosition {
                    orientation360: orientation,
                    pitch,
                    mid_height_air_flow_path,
                } = *position_exhaust;

                Some((orientation, pitch, mid_height_air_flow_path))
            }
            Self::PositiveInputVentilation { .. } => None,
        }
    }

    pub(crate) fn position_intake(&self) -> Option<(Orientation360, f64, f64)> {
        match self {
            Self::PositiveInputVentilation {
                position_intake, ..
            }
            | Self::Mvhr {
                position_intake, ..
            } => Some((
                position_intake.orientation360,
                position_intake.pitch,
                position_intake.mid_height_air_flow_path,
            )),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub struct MechanicalVentilationPosition {
    #[validate]
    pub(crate) orientation360: Orientation360,

    /// Tilt angle of the surface from horizontal, between 0 and 180, where 0 means the external surface is facing up, 90 means the external surface is vertical and 180 means the external surface is facing down (unit: ˚
    #[validate(minimum = 0.)]
    #[validate(maximum = 180.)]
    pub(crate) pitch: f64,

    /// Mid height of air flow path relative to ventilation zone (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) mid_height_air_flow_path: f64,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[validate(custom = validate_measured_combination)]
pub struct MechanicalVentilationLeakageWhenStopped {
    /// Type of back-draught protection fitted, observed at the fan: a damper on the fan body,
    /// a flap or cowl at the outside terminal, or none. Where a fan has both, enter the damper,
    /// which governs the leakage
    pub(crate) back_draught_protection: BackDraughtProtection,

    /// Nominal diameter of the fan's air path, taken from the product data or measured on site.
    /// Only the two sizes for which leakage has been measured can be given; enter the nearer of
    /// them for a fan of any other size
    pub(crate) diameter: ExtractFanDiameter,
}

fn validate_measured_combination(
    leakage: &MechanicalVentilationLeakageWhenStopped,
) -> Result<(), serde_valid::validation::Error> {
    match leakage {
        MechanicalVentilationLeakageWhenStopped {
            back_draught_protection: BackDraughtProtection::None,
            diameter: ExtractFanDiameter::Diameter150mm,
        } => Err(serde_valid::validation::Error::Custom(format!(
            "No stopped-fan leakage data exists for a {} fan with back_draught_protection '{}'",
            leakage.diameter, leakage.back_draught_protection
        ))),
        _ => Ok(()),
    }
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, Eq, Hash, PartialEq, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum BackDraughtProtection {
    #[serde(rename = "internal damper")]
    InternalDamper,
    #[serde(rename = "external terminal")]
    ExternalTerminal,
    #[serde(rename = "none")]
    None,
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, Eq, Hash, PartialEq, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum ExtractFanDiameter {
    #[serde(rename = "100 mm")]
    Diameter100mm,
    #[serde(rename = "150 mm")]
    Diameter150mm,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) enum SupplyAirFlowRateControlType {
    #[serde(rename = "ODA")]
    #[default]
    Oda,
    // commented out from Python
    // #[serde(rename = "LOAD")]
    // Load,
}

#[derive(Clone, Copy, Debug, Default, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) enum SupplyAirTemperatureControlType {
    // commented out from Python
    // #[serde(rename = "CONST")]
    // Constant,
    #[serde(rename = "NO_CTRL")]
    #[default]
    NoControl,
    // commented out from Python
    // #[serde(rename = "LOAD_COM")]
    // LoadCom,
}

#[skip_serializing_none]
#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct MechanicalVentilationDuctwork {
    /// Whether the cross-section of duct is circular or rectangular (square)
    pub(crate) cross_section_shape: DuctShape,

    /// Cross-sectional perimeter length of rectangular ductwork (unit: mm)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) duct_perimeter_mm: Option<f64>,

    #[validate(exclusive_minimum = 0.)]
    pub(crate) internal_diameter_mm: Option<f64>,

    /// (unit: mm)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) external_diameter_mm: Option<f64>,

    /// (unit: m)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) length: f64,

    /// Thermal conductivity of the insulation (unit: W / m K)
    #[validate(exclusive_minimum = 0.)]
    pub(crate) insulation_thermal_conductivity: f64,

    /// (unit: mm)
    #[validate(minimum = 0.)]
    pub(crate) insulation_thickness_mm: f64,

    pub(crate) reflective: bool,

    pub(crate) duct_type: DuctType,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum DuctShape {
    Circular,
    Rectangular,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum DuctType {
    Intake,
    Supply,
    Extract,
    Exhaust,
}

#[derive(Clone, Debug, Deserialize, PartialEq, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct AirTerminalDevice {
    /// Equivalent area of the air terminal device (unit: cm2)
    #[validate(exclusive_minimum = 0.)]
    area_cm2: f64,

    /// Reference pressure difference for an air terminal device (unit: Pa)
    #[validate(exclusive_minimum = 0.)]
    pressure_difference_ref: f64,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(deny_unknown_fields)]
pub struct CombustionAppliance {
    pub(crate) supply_situation: CombustionAirSupplySituation,
    pub(crate) exhaust_situation: FlueGasExhaustSituation,
    pub(crate) fuel_type: CombustionFuelType,
    pub(crate) appliance_type: CombustionApplianceType,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum CombustionAirSupplySituation {
    #[serde(rename = "room_air")]
    RoomAir,

    #[serde(rename = "outside")]
    Outside,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum FlueGasExhaustSituation {
    #[serde(rename = "into_room")]
    IntoRoom,

    #[serde(rename = "into_separate_duct")]
    IntoSeparateDuct,

    #[serde(rename = "into_mech_vent")]
    IntoMechVent,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum CombustionFuelType {
    Wood,
    Gas,
    Oil,
    Coal,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[serde(rename_all = "snake_case")]
pub enum CombustionApplianceType {
    OpenFireplace,
    ClosedWithFan,
    OpenGasFlueBalancer,
    OpenGasKitchenStove,
    OpenGasFire,
    ClosedFire,
}

#[derive(Clone, Copy, Debug, Deserialize_enum_str, Eq, Hash, PartialEq, Serialize_enum_str)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub(crate) enum ApplianceKey {
    Fridge,

    Freezer,

    #[serde(rename = "Fridge-Freezer")]
    FridgeFreezer,

    #[serde(rename = "Otherdevices")]
    OtherDevices,

    Dishwasher,

    #[serde(rename = "Clothes_washing")]
    ClothesWashing,

    #[serde(rename = "Clothes_drying")]
    ClothesDrying,

    Oven,

    Hobs,

    Microwave,

    Kettle,

    #[serde(rename = "lighting")]
    Lighting,
}

impl From<&ApplianceKey> for ArcStr {
    fn from(value: &ApplianceKey) -> Self {
        value.to_string().into()
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(untagged)]
pub enum ApplianceEntry {
    Object(Appliance),
    Reference(ApplianceReference),
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub struct Appliance {
    #[serde(rename = "kWh_per_100cycle")]
    pub(crate) kwh_per_100_cycle: Option<f64>,

    #[serde(rename = "loadshifting")]
    pub(crate) load_shifting: Option<ApplianceLoadShifting>,

    pub(crate) kg_load: Option<f64>,

    #[serde(rename = "kWh_per_annum")]
    pub(crate) kwh_per_annum: Option<f64>,

    #[serde(rename = "Energysupply")]
    pub(crate) energy_supply: Option<EnergySupplyType>,

    #[serde(rename = "kWh_per_cycle")]
    pub(crate) kwh_per_cycle: Option<f64>,

    pub(crate) standard_use: Option<f64>,
}

#[skip_serializing_none]
#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
#[serde(deny_unknown_fields)]
pub(crate) struct ApplianceLoadShifting {
    /// Resolved only against $.SmartApplianceControls: this names the load-shifting
    /// strategy governing when the appliance's demand may be shifted in time. A
    /// SmartApplianceControl is not a setpoint/on-off control, so $.Control keys are
    /// not valid here.
    #[serde(rename = "Control")]
    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::optional_placeholder_reference))]
    pub(crate) control: Option<ArcStr>,

    pub(crate) priority: Option<isize>,

    /// Maximum time that an event may be shifted away from when it was originally intended to occur. This may be up to 24 hours. (unit: hours)
    #[validate(minimum = 0.)]
    #[validate(maximum = 24.)]
    pub(crate) max_shift_hrs: f64,

    /// Value above which the sum demand multiplied by the
    /// weight should not exceed. If a 7hr tariff were used for
    /// the weight timeseries, then this would be a cost. If this value
    /// is 0, then all events will be shifted to the optimal time
    /// within the window, otherwise they will be shifted to the earliest
    /// time at which the weighted demand goes below the limit.
    /// (if there is no time in the window when the weighted demand is below
    /// the limit, then the optimum is chosen.)
    #[validate(minimum = 0.)]
    pub(crate) demand_limit_weighted: f64,

    /// This may be, for example, the hourly cost per
    /// kWh of a 7hr tariff, but could be any time series.
    /// The sum of the other demand and the demand of the
    /// appliance in question at any given time is multiplied
    /// by the value of this timeseries to obtain a figure
    /// that is used to determine whether to shift an event,
    /// and when would be the most appropriate time to shift
    /// the event to.
    pub(crate) weight_timeseries: Vec<f64>,
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
pub enum ApplianceReference {
    Default,

    #[serde(rename = "Not Installed")]
    NotInstalled,
}

#[derive(Clone, Debug, Deserialize, Serialize, Validate)]
#[cfg_attr(feature = "fuzzing", derive(Arbitrary))]
#[cfg_attr(test, derive(PartialEq))]
pub(crate) struct TariffDataInput {
    /// First day of the time series, day of the year, 0 to 365.
    /// If None, it defaults to the simulation start.
    #[validate(minimum = 0)]
    #[validate(maximum = 365)]
    pub(crate) start_day: Option<i32>,

    #[validate(minimum = 0.)]
    #[validate(maximum = 24.)]
    pub(crate) time_series_step: f64,

    #[cfg_attr(feature = "fuzzing", arbitrary(with = arb::arbitrary_arcstr_keyed_indexmap))]
    pub(crate) prices: IndexMap<ArcStr, NumericSchedule>,
}

// class TariffDataInput(StrictBaseModel):
//     time_series_step: HoursDuration24
//     prices: Annotated[dict[str, ScheduleForDouble], Field(description="List of energy prices")]

// The calc_htc_hlp function in the corpus module needs reduced access to an input
// though this may be in the context of a wrapper which cannot guarantee that other data is in the
// right shape. Abstracting this to a trait allows us to define an input that allows partial deserialisation
// from the underlying JSON, and so can ignore areas of the input that it does not refer to.
pub trait InputForCalcHtcHlp {
    fn simulation_time(&self) -> &SimulationTime;
    fn energy_supply(&self) -> &EnergySupplyInput;
    fn external_conditions(&self) -> &ExternalConditionsInput;
    fn control(&self) -> &Control;
    fn infiltration_ventilation(&self) -> &InfiltrationVentilation;
    fn zone(&self) -> &ZoneDictionary;
    fn temp_internal_air_static_calcs(&self) -> f64;
}

impl InputForCalcHtcHlp for Input {
    fn simulation_time(&self) -> &SimulationTime {
        &self.simulation_time
    }

    fn energy_supply(&self) -> &EnergySupplyInput {
        &self.energy_supply
    }

    fn external_conditions(&self) -> &ExternalConditionsInput {
        self.external_conditions.as_ref()
    }

    fn control(&self) -> &Control {
        &self.control
    }

    fn infiltration_ventilation(&self) -> &InfiltrationVentilation {
        &self.infiltration_ventilation
    }

    fn zone(&self) -> &ZoneDictionary {
        &self.zone
    }

    fn temp_internal_air_static_calcs(&self) -> f64 {
        self.temp_internal_air_static_calcs
    }
}

// code to set up a MaybeArbitrary trait that will be constrained by Arbitrary if that exists (because the fuzzing feature is enabled)

#[cfg(feature = "fuzzing")]
pub(crate) trait MaybeArbitrary: for<'a> Arbitrary<'a> {}

#[cfg(feature = "fuzzing")]
impl<T> MaybeArbitrary for T where T: for<'a> Arbitrary<'a> {}

#[cfg(not(feature = "fuzzing"))]
pub(crate) trait MaybeArbitrary {}

#[cfg(not(feature = "fuzzing"))]
impl<T> MaybeArbitrary for T {}

/// module for defining custom logic for implementing arbitrary::Arbitrary for input types, in order to facilitate fuzzing
#[cfg(feature = "fuzzing")]
pub(crate) mod arb {
    use super::*;
    use arbitrary::unstructured::Int;
    use arbitrary::{Result, Unstructured};
    use num_traits::Saturating;
    use smallvec::SmallVec;
    use std::ops::{Bound, RangeBounds};

    pub(crate) fn arbitrary_arcstr(u: &mut Unstructured<'_>) -> Result<ArcStr> {
        let s: &str = u.arbitrary()?;
        Ok(ArcStr::from(s))
    }

    pub(crate) fn placeholder_reference(_u: &mut Unstructured<'_>) -> Result<ArcStr> {
        Ok(arcstr::literal!("placeholder"))
    }

    pub(crate) fn optional_placeholder_reference(
        _u: &mut Unstructured<'_>,
    ) -> Result<Option<ArcStr>> {
        Ok(Some(arcstr::literal!("placeholder")))
    }

    pub(crate) fn vec_of_placeholder_references(_u: &mut Unstructured<'_>) -> Result<Vec<ArcStr>> {
        Ok(vec![arcstr::literal!("placeholder")])
    }

    pub(crate) fn optional_vec_of_placeholder_references(
        _u: &mut Unstructured<'_>,
    ) -> Result<Option<Vec<ArcStr>>> {
        Ok(Some(vec![arcstr::literal!("placeholder")]))
    }

    pub(crate) fn current_hem_version(_u: &mut Unstructured<'_>) -> Result<ArcStr> {
        Ok(arcstr::literal!(HEM_VERSION))
    }

    /// Generator of any indexmap of shape IndexMap<ArcStr, T> where the keys do not reference other input items
    pub(crate) fn arbitrary_arcstr_keyed_indexmap<T>(
        u: &mut Unstructured<'_>,
    ) -> Result<IndexMap<ArcStr, T>>
    where
        T: for<'a> Arbitrary<'a>,
    {
        let zone_count = u.int_in_range(0..=2)?;
        (0..zone_count)
            .map(|_| Ok((arbitrary_arcstr(u)?, u.arbitrary()?)))
            .collect()
    }

    pub fn gen_f64(u: &mut Unstructured<'_>, range: impl RangeBounds<f64>) -> Result<f64> {
        let lo = match range.start_bound() {
            Bound::Included(&v) => v,
            Bound::Excluded(&v) => v.next_up(),
            Bound::Unbounded => -1e12,
        };

        let hi = match range.end_bound() {
            Bound::Included(&v) => v,
            Bound::Excluded(&v) => v.next_down(),
            Bound::Unbounded => 1e12,
        };

        debug_assert!(lo.is_finite() && hi.is_finite() && lo <= hi);

        // 1 in 8 chance to hit exact endpoints
        if u.ratio(1, 8)? {
            return Ok(*u.choose(&[lo, hi])?);
        }

        let raw: u64 = u.int_in_range(0..=u64::MAX)?;
        let ratio = (raw as f64) / (u64::MAX as f64);
        Ok((lo + ratio * (hi - lo)).clamp(lo, hi))
    }

    pub fn some_gen_f64(
        u: &mut Unstructured<'_>,
        range: impl RangeBounds<f64>,
    ) -> Result<Option<f64>> {
        Ok(Some(gen_f64(u, range)?))
    }

    pub fn gen_int<T>(u: &mut Unstructured<'_>, range: impl RangeBounds<T> + Clone) -> Result<T>
    where
        T: Int + Copy + PartialOrd + From<u8> + Saturating,
    {
        let one = T::from(1);

        let lo = match range.start_bound() {
            Bound::Included(&v) => v,
            Bound::Excluded(&v) => v.saturating_add(one),
            Bound::Unbounded => T::ZERO,
        };

        let hi = match range.end_bound() {
            Bound::Included(&v) => v,
            Bound::Excluded(&v) => v.saturating_sub(one),
            Bound::Unbounded => T::MAX,
        };

        debug_assert!(lo <= hi, "invalid integer range bounds");

        u.int_in_range(lo..=hi)
    }

    pub fn vec_of_f64s(
        u: &mut Unstructured,
        len: usize,
        range: impl RangeBounds<f64> + Clone,
    ) -> Result<Vec<f64>> {
        let mut vec = Vec::with_capacity(len);
        for _ in 0..len {
            vec.push(gen_f64(u, range.clone())?);
        }

        Ok(vec)
    }

    impl<'a> Arbitrary<'a> for Input {
        fn arbitrary(u: &mut Unstructured<'a>) -> Result<Self> {
            let energy_supply = arbitrary_arcstr_keyed_indexmap(u)?;
            let control = arbitrary_arcstr_keyed_indexmap(u)?;
            let zone = arbitrary_arcstr_keyed_indexmap(u)?;
            let simulation_time: SimulationTime = u.arbitrary()?;

            let ctx = GenContext {
                controls: control.keys().cloned().collect(),
                energy_supplies: energy_supply.keys().cloned().collect(),
                zones: zone.keys().cloned().collect(),
                simulation_timesteps: simulation_time.total_steps(),
            };

            Ok(Self {
                metadata: u.arbitrary()?,
                appliance_gains: arbitrary_arcstr_keyed_indexmap(u)?,
                cold_water_source: arbitrary_arcstr_keyed_indexmap(u)?,
                control,
                energy_supply,
                water_heating_events: u.arbitrary()?,
                external_conditions: ExternalConditionsInput::arbitrary_with_context(u, &ctx)?
                    .into(),
                heat_source_wet: arbitrary_arcstr_keyed_indexmap(u)?,
                hot_water_demand: u.arbitrary()?,
                hot_water_source: arbitrary_arcstr_keyed_indexmap(u)?,
                infiltration_ventilation: InfiltrationVentilation::arbitrary_with_context(u, &ctx)?,
                internal_gains: arbitrary_arcstr_keyed_indexmap(u)?,
                on_site_generation: arbitrary_arcstr_keyed_indexmap(u)?,
                pre_heated_water_source: arbitrary_arcstr_keyed_indexmap(u)?,
                simulation_time,
                smart_appliance_controls: arbitrary_arcstr_keyed_indexmap(u)?,
                space_cool_system: arbitrary_arcstr_keyed_indexmap(u)?,
                space_heat_system: arbitrary_arcstr_keyed_indexmap(u)?,
                tariff_data: u.arbitrary()?,
                temp_internal_air_static_calcs: u.arbitrary()?,
                waste_water_heat_recovery: arbitrary_arcstr_keyed_indexmap(u)?,
                zone,
                zone_processing_order: None,
            })
        }
    }

    /// A struct containing common information for the current generation of input - usually keys from e.g. energy supplies and controls
    struct GenContext {
        controls: SmallVec<[ArcStr; 2]>,
        energy_supplies: SmallVec<[ArcStr; 2]>,
        zones: SmallVec<[ArcStr; 2]>,
        simulation_timesteps: usize,
    }

    impl GenContext {
        fn optional_control(&self, u: &mut Unstructured<'_>) -> Result<Option<ArcStr>> {
            Ok(if u.ratio(2, 7)? {
                None
            } else {
                Some(self.control(u)?)
            })
        }

        fn control(&self, u: &mut Unstructured<'_>) -> Result<ArcStr> {
            Ok(self.controls[u.int_in_range(0..=(self.controls.len() - 1))?].clone())
        }

        fn energy_supply(&self, u: &mut Unstructured<'_>) -> Result<ArcStr> {
            Ok(self.energy_supplies[u.int_in_range(0..=(self.energy_supplies.len() - 1))?].clone())
        }

        fn zone(&self, u: &mut Unstructured<'_>) -> Result<ArcStr> {
            Ok(self.zones[u.int_in_range(0..=(self.zones.len() - 1))?].clone())
        }
    }

    trait ArbitraryWithContext<'a>: Arbitrary<'a> {
        fn arbitrary_with_context(u: &mut Unstructured<'a>, ctx: &GenContext) -> Result<Self>;
    }

    // series of implementations of ArbitraryWithContext
    // the pattern is generally that we generate an arbitrary value containing placeholders, then
    // override some fields with information from the context (such as number of simulation
    // timesteps, energy supply names, and so on)

    impl<'a> Arbitrary<'a> for SimulationTime {
        fn arbitrary(_u: &mut arbitrary::Unstructured<'a>) -> arbitrary::Result<Self> {
            // just use 4 days at an FHS-esque simulation time step (a half-hour)
            Ok(SimulationTime::new(0., 96., 0.5))
        }
    }

    impl<'a> ArbitraryWithContext<'a> for ExternalConditionsInput {
        fn arbitrary_with_context(u: &mut Unstructured<'a>, ctx: &GenContext) -> Result<Self> {
            let mut base: Self = u.arbitrary()?;

            let GenContext {
                simulation_timesteps,
                ..
            } = *ctx;

            // now override where are using contextual information
            base.air_temperatures = Some(vec_of_f64s(u, simulation_timesteps, -100.0..70.0)?);
            base.diffuse_horizontal_radiation =
                Some(vec_of_f64s(u, simulation_timesteps, 0.0..1000.0)?);
            base.direct_beam_radiation = Some(vec_of_f64s(u, simulation_timesteps, 0.0..1000.0)?);
            base.solar_reflectivity_of_ground =
                Some(vec_of_f64s(u, simulation_timesteps, 0.0..1.0)?);
            base.wind_directions = Some(
                (0..simulation_timesteps)
                    .map(|_| u.arbitrary())
                    .collect::<Result<_, _>>()?,
            );
            base.wind_speeds = Some(vec_of_f64s(u, simulation_timesteps, 0.0..300.0)?);

            Ok(base)
        }
    }

    impl<'a> ArbitraryWithContext<'a> for InfiltrationVentilation {
        fn arbitrary_with_context(u: &mut Unstructured<'a>, ctx: &GenContext) -> Result<Self> {
            let mut base: Self = u.arbitrary()?;

            base.control_window_adjust = ctx.optional_control(u)?;
            base.mechanical_ventilation = base
                .mechanical_ventilation
                .keys()
                .map(|key| {
                    Ok((
                        key.clone(),
                        MechanicalVentilation::arbitrary_with_context(u, ctx)?,
                    ))
                })
                .collect::<Result<_, _>>()?;
            base.vent_adjust_controls =
                VentAdjustControlReferences::arbitrary_with_context(u, ctx)?;

            Ok(base)
        }
    }

    impl<'a> ArbitraryWithContext<'a> for VentAdjustControlReferences {
        fn arbitrary_with_context(u: &mut Unstructured<'a>, ctx: &GenContext) -> Result<Self> {
            Ok(if u.ratio(5, 7)? {
                Self::Unified {
                    control_vent_adjust: ctx.control(u)?,
                }
            } else {
                Self::Bounded {
                    control_vent_adjust_min: ctx.optional_control(u)?,
                    control_vent_adjust_max: ctx.optional_control(u)?,
                }
            })
        }
    }

    impl<'a> ArbitraryWithContext<'a> for MechanicalVentilation {
        fn arbitrary_with_context(u: &mut Unstructured<'a>, ctx: &GenContext) -> Result<Self> {
            let mut base: Self = u.arbitrary()?;

            base.control = ctx.optional_control(u)?;
            base.energy_supply = ctx.energy_supply(u)?;

            Ok(base)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::space_heat_demand::ventilation::MechVentType;
    use rstest::*;
    use serde::de::DeserializeOwned;
    use std::fs::File;
    use std::io::BufReader;
    use std::sync::LazyLock;
    use walkdir::{DirEntry, WalkDir};

    #[fixture]
    fn core_files() -> Vec<DirEntry> {
        files_with_root("./examples/input/core")
    }

    fn files_with_root(root: &str) -> Vec<DirEntry> {
        WalkDir::new(root)
            .into_iter()
            .filter_map(Result::ok)
            .filter(|e| {
                !e.file_type().is_dir()
                    && e.file_name().to_str().unwrap().ends_with("json")
                    // exclude FHS input files from unit test runs as they are very long
                    // and rest of files give a good spread
                    && !e.file_name().to_str().unwrap().contains("FHS")
                    && !e
                    .path()
                    .parent()
                    .unwrap()
                    .to_str()
                    .unwrap()
                    .ends_with("results") // don't test against files in results output directories
            })
            .collect_vec()
    }

    #[rstest]
    fn should_successfully_parse_all_core_demo_files(core_files: Vec<DirEntry>) {
        for entry in core_files {
            let parsed: Result<Input, _> =
                serde_json::from_reader(BufReader::new(File::open(entry.path()).unwrap()));
            assert!(
                parsed.is_ok(),
                "error was {:?} when parsing file {}",
                parsed.err().unwrap(),
                entry.file_name().to_str().unwrap()
            );
        }
    }

    #[rstest]
    fn should_successfully_deserialise_all_core_demo_files(core_files: Vec<DirEntry>) {
        for entry in core_files {
            let input: Result<Input, _> =
                serde_json::from_reader(File::open(entry.path()).unwrap());
            assert!(
                input.is_ok(),
                "error was {:?} when parsing file {}",
                input.err().unwrap(),
                entry.file_name().to_str().unwrap()
            );
        }
    }

    #[rstest]
    fn test_all_demo_files_deserialize_and_serialize(core_files: Vec<DirEntry>) {
        for entry in core_files {
            let input: Input =
                serde_json::from_reader(BufReader::new(File::open(entry.path()).unwrap()))
                    .unwrap_or_else(|e| {
                        panic!(
                            "Failed deserializing {} - {e:?}",
                            entry.file_name().to_str().unwrap()
                        )
                    });
            let json = serde_json::to_string_pretty(&input.clone()).unwrap();
            let recreated_input: Input = serde_json::from_str(&json).unwrap();
            assert_eq!(input, recreated_input,);
        }
    }

    #[rstest]
    fn test_total_floor_area(baseline_demo_file_input: Input) {
        assert_eq!(baseline_demo_file_input.total_floor_area(), 48.);
    }

    #[fixture]
    fn baseline_demo_file_input(baseline_demo_file_json: JsonValue) -> Input {
        serde_json::from_value(baseline_demo_file_json).unwrap()
    }

    #[fixture]
    fn baseline_demo_file_json() -> JsonValue {
        let file = include_str!("../examples/input/core/short/demo.json");
        serde_json::from_str(file).unwrap()
    }

    fn merge_json_onto_base(base: JsonValue, add: &JsonValue) -> JsonValue {
        let mut merged = base;
        for (key, value) in add.as_object().unwrap() {
            merged
                .as_object_mut()
                .unwrap()
                .insert(key.clone(), value.clone());
        }
        merged
    }

    /// Test WWHRS validation with empty configuration.
    #[rstest]
    fn test_validate_shower_waste_water_heat_recovery_systems_empty(
        baseline_demo_file_json: JsonValue,
    ) {
        let modified_input = merge_json_onto_base(
            baseline_demo_file_json,
            &json!({
                "WWHRS": null,
                "HotWaterDemand": {}
            }),
        );
        let input: Result<Input, _> = serde_json::from_value(modified_input);
        assert!(input.is_ok());
    }

    /// Test WWHRS validation with valid mixer shower configuration.
    #[rstest]
    fn test_validate_shower_waste_water_heat_recovery_systems_valid_mixer_shower(
        baseline_demo_file_json: JsonValue,
    ) {
        let modified_input = merge_json_onto_base(
            baseline_demo_file_json,
            &json!({
                "WWHRS": {
                    "WWHRS1": {
                        "ColdWaterSource": "mains water",
                        "flow_rates": [5, 7, 9, 11, 13],
                        "system_a_efficiencies": [44.8, 39.1, 34.8, 31.4, 28.6],
                        "system_a_utilisation_factor": 0.7,
                        "system_b_efficiency_factor": 0.81,
                        "type": "WWHRS_Instantaneous",
                    }
                },
                "HotWaterDemand": {
                    "Shower": {
                        "Shower1": {
                            "type": "MixerShower",
                            "ColdWaterSource": "mains water",
                            "flowrate": 15,
                            "WWHRS": "WWHRS1",
                            "WWHRS_configuration": "B",
                        },
                    },
                },
            }),
        );
        let input: Result<Input, _> = serde_json::from_value(modified_input);
        assert!(input.is_ok());
    }

    // there is a test in the Python here that checks for invalid references - not bringing this over because
    // we will detect bad references while building the corpus

    mod test_validate_multiple_cross_references {
        use crate::input::tests::{baseline_demo_file_json, merge_json_onto_base};
        use crate::input::{ApplianceLoadShifting, Input};
        use arcstr::ArcStr;
        use rstest::rstest;
        use serde_json::{json, Value as JsonValue};
        use serde_valid::Validate;

        #[rstest]
        fn test_validate_smart_appliance_control_name_not_found(
            baseline_demo_file_json: JsonValue,
        ) {
            let mut modified_input = baseline_demo_file_json;
            let load_shifting = serde_json::to_value(ApplianceLoadShifting {
                control: Some("incorrect".into()),
                priority: None,
                max_shift_hrs: 0.0,
                demand_limit_weighted: 0.0,
                weight_timeseries: vec![],
            })
            .unwrap();

            modified_input["ApplianceGains"]["lighting"]["loadshifting"] = load_shifting;

            let input = serde_json::from_value::<Input>(modified_input).unwrap();

            if let Err(e) = input.validate() {
                assert!(e.to_string().contains("Provided appliance gains loadshifting control name 'incorrect' does not exist in Input.SmartApplianceControls"));
            } else {
                panic!("Expected validation error");
            }
        }

        #[rstest]
        fn test_validate_smart_appliance_control_names_found(baseline_demo_file_json: JsonValue) {
            let mut modified_input = merge_json_onto_base(
                baseline_demo_file_json,
                &json!({
                    "SmartApplianceControls":{
                        "SmartApplianceControl": {
                            "Appliances": [],
                            "battery24hr": {
                                "battery_state_of_charge": { "": [0.] },
                                "energy_into_battery_from_generation": { "": [0.] },
                                "energy_into_battery_from_grid": { "": [0.] },
                                "energy_out_of_battery": { "": [0.] }
                            },
                            "non_appliance_demand_24hr": {},
                            "power_timeseries": { "": [0.] },
                            "time_series_step": 1
                        }
                    }
                }),
            );

            let control_name: ArcStr = "SmartApplianceControl".into();

            let load_shifting = serde_json::to_value(ApplianceLoadShifting {
                control: Some(control_name),
                priority: None,
                max_shift_hrs: 0.0,
                demand_limit_weighted: 0.0,
                weight_timeseries: vec![],
            })
            .unwrap();

            modified_input["ApplianceGains"]["lighting"]["loadshifting"] = load_shifting;

            let input = serde_json::from_value::<Input>(modified_input).unwrap();
            assert!(input.validate().is_ok());
        }
    }

    static MINIMAL_TEST_DATA: LazyLock<JsonValue> = LazyLock::new(|| {
        json!({
            "air_flow_rate": 100.0,
            "test_letter": "A",
            "capacity": 8.4,
            "cop": 4.6,
            "design_flow_temp": 35,
            "temp_outlet": 34,
            "temp_source": 0,
            "temp_test": -7,
        })
    });

    #[rstest]
    fn test_validate_time_series(baseline_demo_file_json: JsonValue) {
        let mut modified_input = baseline_demo_file_json.clone();
        modified_input["ColdWaterSource"]["mains water"]["temperatures"] = json!([0.0]);

        let input = serde_json::from_value::<Input>(modified_input).unwrap();
        if let Err(e) = input.validate() {
            assert!(
                e.to_string().contains("ColdWaterSource.temperatures does not contain enough values to cover the simulation."),
            );
        } else {
            panic!("Expected validation error");
        }
        assert!(input.validate().is_err());
    }

    fn create_heat_pump_config(source_type: HeatPumpSourceType) -> JsonValue {
        json!({
            "hp": {
                "type": "HeatPump",
                "EnergySupply": "mains elec",
                "source_type": source_type,
                "sink_type": "Water",
                "backup_ctrl_type": "TopUp",
                "time_delay_backup": 1.0,
                "modulating_control": true,
                "min_modulation_rate_35": 0.35,
                "min_modulation_rate_55": 0.4,
                "time_constant_onoff_operation": 140,
                "temp_return_feed_max": 70.0,
                "temp_lower_operating_limit": -5.0,
                "min_temp_diff_flow_return_for_hp_to_operate": 0.0,
                "var_flow_temp_ctrl_during_test": true,
                "power_heating_circ_pump": 0.015,
                "power_source_circ_pump": 0.010,
                "power_standby": 0.015,
                "power_crankcase_heater": 0.01,
                "power_off": 0.015,
                "power_max_backup": 3.0,
                "MechanicalVentilation": "mechvent1",
                "test_data_EN14825": [*MINIMAL_TEST_DATA],
            }
        })
    }

    fn create_ventilation_config(vent_type: MechVentType) -> JsonValue {
        if vent_type == MechVentType::Mvhr {
            json!({
                "sup_air_flw_ctrl": "ODA",
                "sup_air_temp_ctrl": "NO_CTRL",
                "vent_type": vent_type,
                "SFP": 1.5,
                "EnergySupply": "mains elec",
                "design_outdoor_air_flow_rate": 0.5,
                "position_intake": {
                    "orientation360": 180,
                    "pitch": 90,
                    "mid_height_air_flow_path": 3.0,
                },
                "position_exhaust": {
                    "orientation360": 0,
                    "pitch": 90,
                    "mid_height_air_flow_path": 2.0,
                },
                "mvhr_eff": 0.80,
                "mvhr_location": "outside",
                "ductwork": [
                    {
                        "cross_section_shape": "circular",
                        "internal_diameter_mm": 200,
                        "external_diameter_mm": 300,
                        "length": 10.0,
                        "insulation_thermal_conductivity": 0.023,
                        "insulation_thickness_mm": 100,
                        "reflective": false,
                        "duct_type": "supply",
                    },
                    {
                        "cross_section_shape": "circular",
                        "internal_diameter_mm": 200,
                        "external_diameter_mm": 300,
                        "length": 10.0,
                        "insulation_thermal_conductivity": 0.023,
                        "insulation_thickness_mm": 100,
                        "reflective": false,
                        "duct_type": "extract",
                    },
                    {
                        "cross_section_shape": "circular",
                        "internal_diameter_mm": 200,
                        "external_diameter_mm": 300,
                        "length": 10.0,
                        "insulation_thermal_conductivity": 0.023,
                        "insulation_thickness_mm": 100,
                        "reflective": false,
                        "duct_type": "intake",
                    },
                    {
                        "cross_section_shape": "circular",
                        "internal_diameter_mm": 200,
                        "external_diameter_mm": 300,
                        "length": 10.0,
                        "insulation_thermal_conductivity": 0.023,
                        "insulation_thickness_mm": 100,
                        "reflective": false,
                        "duct_type": "exhaust",
                    },
                ],
            })
        } else {
            let mut json = json!({
                "sup_air_flw_ctrl": "ODA",
                "sup_air_temp_ctrl": "NO_CTRL",
                "vent_type": vent_type,
                "Control": format!("{}_Control", vent_type.to_string().replace(' ', "_")),
                "SFP": 1.5,
                "EnergySupply": "mains elec",
                "design_outdoor_air_flow_rate": 0.5,
                "orientation360": 180,
                "pitch": 90,
                "mid_height_air_flow_path": 2,
            });

            if vent_type == MechVentType::IntermittentMev {
                json["leakage_when_stopped"] = json!({
                    "back_draught_protection": "internal damper",
                    "diameter": "100 mm"
                });
            }

            json
        }
    }

    fn create_control_config() -> JsonValue {
        json!({
            "type": "SetpointTimeControl",
            "start_day": 0,
            "time_series_step": 0.5,
            "schedule": {"main": [{"repeat": 7, "value": "day"}]},
        })
    }

    fn create_elec_storage_heater_config() -> JsonValue {
        json!({
            "type": "ElecStorageHeater",
            "pwr_in": 3.7,
            "rated_power_instant": 2.5,
            "storage_capacity": 20,
            "state_of_charge_init": 0,
            "air_flow_type": "fan-assisted",
            "frac_convective": 0.7,
            "fan_pwr": 11.0,
            "n_units": 1,
            "EnergySupply": "mains elec",
            "Control": "hw timer",
            "ControlCharger": "hw timer",
            "Zone": "zone 1",
            "dry_core_min_output": [
                [0, 0],
                [0.001, 0.0000005],
                [0.002, 0.000002],
                [0.003, 0.0000045],
                [0.005, 0.0000125],
                [0.0075, 0.000028125],
                [0.01, 0.00005],
                [0.015, 0.0001125],
                [0.02, 0.0002],
                [0.03, 0.00045],
                [0.05, 0.00125],
                [0.1, 0.005],
                [0.2, 0.02],
                [0.3, 0.045],
                [0.4, 0.08],
                [0.5, 0.125],
                [0.6, 0.18],
                [0.7, 0.245],
                [0.8, 0.32],
                [0.9, 0.405],
                [1, 0.5],
            ],
            "dry_core_max_output": [
                [0, 0],
                [0.001, 1.40420839159243],
                [0.002, 1.66989461022824],
                [0.003, 1.84804217294461],
                [0.005, 2.09978130694835],
                [0.0075, 2.32379000772445],
                [0.01, 2.49707487017269],
                [0.015, 2.76346761095814],
                [0.02, 2.96953920230386],
                [0.03, 3.286335345031],
                [0.05, 3.73399786373087],
                [0.1, 4.44049682695371],
                [0.2, 5.28067042076036],
                [0.3, 5.84402247855178],
                [0.4, 6.27981083635263],
                [0.5, 6.64009151820193],
                [0.6, 6.94975311172961],
                [0.7, 7.2228080610163],
                [0.8, 7.46799572746174],
                [0.9, 7.69116611513221],
                [1, 7.89644407771495],
            ],
        })
    }

    fn create_heat_battery_config() -> JsonValue {
        json!({
            "hb1": {
                "type": "HeatBattery",
                "battery_type": "pcm",
                "EnergySupply": "mains elec",
                "ControlCharge": "hb_charge_control",
                "A": 174.33952,
                "B": -931.565,
                "electricity_circ_pump": 0.06,
                "electricity_standby": 0.0244,
                "flow_rate_l_per_min": 10,
                "heat_storage_kJ_per_K_above_Phase_transition": 381.5,
                "heat_storage_kJ_per_K_below_Phase_transition": 305.2,
                "heat_storage_kJ_per_K_during_Phase_transition": 12317,
                "inlet_diameter_mm": 6.5,
                "max_rated_losses": 0.1,
                "max_temperature": 80,
                "number_of_units": 1,
                "phase_transition_temperature_lower": 57,
                "phase_transition_temperature_upper": 59,
                "rated_charge_power": 20.0,
                "simultaneous_charging_and_discharging": false,
                "temp_init": 80,
                "velocity_in_HEX_tube_at_1_l_per_min_m_per_s": 0.035,
            }
        })
    }

    fn create_heat_battery_charge_control_config(logic_type: &str) -> JsonValue {
        json!({
            "type": "ChargeControl",
            "start_day": 0,
            "time_series_step": 1,
            "logic_type": logic_type,
            "charge_level": 1.0,
            "schedule": {"main": [{"value": true, "repeat": 24}]},
        })
    }

    fn create_storage_heater_charge_control_config(logic_type: &str) -> JsonValue {
        let mut json = json!({
            "type": "ChargeControl",
            "start_day": 0,
            "time_series_step": 1,
            "logic_type": logic_type,
            "charge_level": 1.0,
            "schedule": {"main": [{"value": true, "repeat": 24}]},
        });
        if ["automatic", "celect", "hhrsh"].contains(&logic_type) {
            json["temp_charge_cut"] = json!(20.5);
        }

        json
    }

    /// Helper method to create complete exhaust air heat pump configuration.
    fn create_exhaust_air_heat_pump_config(
        base_input: &JsonValue,
        source_type: HeatPumpSourceType,
        vent_type: MechVentType,
    ) -> JsonValue {
        let mut modified_input = base_input.clone();
        let modified_input_obj = modified_input.as_object_mut().unwrap();

        modified_input_obj.insert("HeatSourceWet".into(), create_heat_pump_config(source_type));
        let mut cloned_infiltration_ventilation = base_input["InfiltrationVentilation"].clone();
        let new_infiltration_ventilation = cloned_infiltration_ventilation.as_object_mut().unwrap();
        new_infiltration_ventilation.insert(
            "MechanicalVentilation".into(),
            json!({"mechvent1": create_ventilation_config(vent_type)}),
        );
        modified_input_obj.insert(
            "InfiltrationVentilation".into(),
            json!(new_infiltration_ventilation),
        );

        modified_input
    }

    /// Test that compatible exhaust air heat pump and ventilation combinations pass validation.
    #[rstest]
    fn test_validate_exhaust_air_heat_pump_ventilation_compatibility_valid_combinations(
        baseline_demo_file_json: JsonValue,
    ) {
        let valid_combinations = [
            (HeatPumpSourceType::ExhaustAirMEV, MechVentType::Mvhr),
            (
                HeatPumpSourceType::ExhaustAirMEV,
                MechVentType::CentralisedContinuousMev,
            ),
            (HeatPumpSourceType::ExhaustAirMVHR, MechVentType::Mvhr),
            (HeatPumpSourceType::ExhaustAirMixed, MechVentType::Mvhr),
        ];

        for (source_type, vent_type) in valid_combinations {
            let mut modified_input = create_exhaust_air_heat_pump_config(
                &baseline_demo_file_json,
                source_type,
                vent_type,
            );
            let modified_input_control_node = modified_input
                .get_mut("Control")
                .unwrap()
                .as_object_mut()
                .unwrap();
            modified_input_control_node.insert("MVHR_Control".into(), create_control_config());
            modified_input_control_node.insert(
                "Centralised_continuous_MEV_Control".into(),
                create_control_config(),
            );
            let input: Result<Input, _> = serde_json::from_value(modified_input);
            assert!(input.is_ok());
            let input = input.unwrap();
            assert!(
                input.validate().is_ok(),
                "compatibility expected: source_type: {:?}, vent_type: {:?}",
                source_type,
                vent_type
            );
        }
    }

    #[rstest]
    fn test_validate_exhaust_air_heat_pump_ventilation_compatibility_invalid_combinations(
        baseline_demo_file_json: JsonValue,
    ) {
        let invalid_combinations = [
            (
                HeatPumpSourceType::ExhaustAirMEV,
                MechVentType::IntermittentMev,
            ),
            (
                HeatPumpSourceType::ExhaustAirMEV,
                MechVentType::DecentralisedContinuousMev,
            ),
            (
                HeatPumpSourceType::ExhaustAirMVHR,
                MechVentType::IntermittentMev,
            ),
            (
                HeatPumpSourceType::ExhaustAirMixed,
                MechVentType::DecentralisedContinuousMev,
            ),
        ];

        for (source_type, vent_type) in invalid_combinations {
            let mut modified_input = create_exhaust_air_heat_pump_config(
                &baseline_demo_file_json,
                source_type,
                vent_type,
            );
            let modified_input_control_node = modified_input
                .get_mut("Control")
                .unwrap()
                .as_object_mut()
                .unwrap();
            modified_input_control_node
                .insert("Intermittent_MEV_Control".into(), create_control_config());
            modified_input_control_node.insert(
                "Decentralised_continuous_MEV_Control".into(),
                create_control_config(),
            );
            let input: Input = serde_json::from_value(modified_input).unwrap();
            assert!(input.validate().is_err());
        }
    }

    fn load_short_demo_file(file_name: &str) -> JsonValue {
        let file_reader =
            BufReader::new(File::open(format!("./examples/input/core/short/{file_name}")).unwrap());

        serde_json::from_reader(file_reader).unwrap()
    }

    #[rstest]
    #[case(
        "HotWaterSource",
        "hw cylinder",
        "HotWaterSource['hw cylinder'].HeatSource['hp'] (heat pump 'hp')"
    )]
    #[case(
        "PreHeatedWaterSource",
        "pre-heat tank1",
        "PreHeatedWaterSource['pre-heat tank1'].HeatSource['hp1'] (heat pump 'hp1')"
    )]
    #[case(
        "SpaceHeatSystem",
        "zone 1 radiators",
        "SpaceHeatSystem['zone 1 radiators'].HeatSource (heat pump 'hp')"
    )]
    /// Test that a heat pump service without an upper flow temperature limit is rejected.
    fn test_validate_heat_pump_services_temp_flow_limit_upper_missing(
        #[case] container: &str,
        #[case] object_name: &str,
        #[case] _expected_location: &str,
    ) {
        let mut modified_input = load_short_demo_file("demo_3tanks_3hps.json");
        for heat_source in heat_source_dicts(
            modified_input
                .get_mut(container)
                .unwrap()
                .get_mut(object_name)
                .unwrap()
                .as_object_mut()
                .unwrap(),
        ) {
            heat_source.remove("temp_flow_limit_upper");
        }

        let input: Input = serde_json::from_value(modified_input).unwrap();

        assert!(input.validate().is_err());
    }

    #[rstest]
    /// Test that a heat pump serving a smart hot water tank needs the upper flow limit.
    fn test_validate_heat_pump_services_temp_flow_limit_upper_smart_tank() {
        let mut modified_input = load_short_demo_file("demo_hp_smart_hot_water_tank.json");
        modified_input
            .get_mut("HotWaterSource")
            .unwrap()
            .get_mut("hw cylinder")
            .unwrap()
            .get_mut("HeatSource")
            .unwrap()
            .get_mut("hp")
            .unwrap()
            .as_object_mut()
            .unwrap()
            .remove("temp_flow_limit_upper");

        let input: Input = serde_json::from_value(modified_input).unwrap();

        assert!(input.validate().is_err());
    }

    #[rstest]
    /// Test that every heat pump service missing the upper flow limit is reported at once.
    fn test_validate_heat_pump_services_temp_flow_limit_upper_all_reported() {
        let mut modified_input = load_short_demo_file("demo_3tanks_3hps.json");
        for container in ["HotWaterSource", "PreHeatedWaterSource", "SpaceHeatSystem"] {
            for obj in modified_input
                .get_mut(container)
                .unwrap()
                .as_object_mut()
                .unwrap()
                .values_mut()
            {
                for heat_source in heat_source_dicts(obj.as_object_mut().unwrap()) {
                    heat_source.remove("temp_flow_limit_upper");
                }
            }
        }

        let input: Input = serde_json::from_value(modified_input).unwrap();

        assert!(input.validate().is_err());
    }

    #[rstest]
    /// Test that services of a heat source other than a heat pump may omit the limit.
    fn test_validate_heat_pump_services_temp_flow_limit_upper_not_needed_for_boiler() {
        let mut modified_input = load_short_demo_file("demo_regularBoiler.json");
        for container in ["HotWaterSource", "SpaceHeatSystem"] {
            for obj in modified_input
                .get_mut(container)
                .unwrap()
                .as_object_mut()
                .unwrap()
                .values_mut()
            {
                for heat_source in heat_source_dicts(obj.as_object_mut().unwrap()) {
                    heat_source.remove("temp_flow_limit_upper");
                }
            }
        }

        let input: Input = serde_json::from_value(modified_input).unwrap();

        assert!(input.validate().is_ok());
    }

    #[rstest]
    /// Test that services of another heat source may omit the limit beside a heat pump.
    ///
    /// The heat battery hb1 serves the hot water cylinder and both space heating systems,
    /// alongside the heat pump hp, so the check runs and has to tell the two apart.
    fn test_validate_heat_pump_services_temp_flow_limit_upper_not_needed_beside_heat_pump() {
        let mut modified_input = load_short_demo_file("demo_hp_pcm_hydronic.json");
        for container in ["HotWaterSource", "SpaceHeatSystem"] {
            for obj in modified_input
                .get_mut(container)
                .unwrap()
                .as_object_mut()
                .unwrap()
                .values_mut()
            {
                for heat_source in heat_source_dicts(obj.as_object_mut().unwrap()) {
                    assert_eq!(heat_source["name"], json!("hb1"));
                    heat_source.remove("temp_flow_limit_upper");
                }
            }
        }

        let input: Input = serde_json::from_value(modified_input).unwrap();

        assert!(input.validate().is_ok());
    }

    #[rstest]
    /// Test that a heat pump wet distribution system no zone lists still needs the limit.
    fn test_validate_heat_pump_services_temp_flow_limit_upper_unassigned() {
        let mut modified_input = load_short_demo_file("demo_3tanks_3hps.json");
        let mut unassigned = modified_input["SpaceHeatSystem"]["zone 1 radiators"].clone();
        unassigned
            .get_mut("HeatSource")
            .unwrap()
            .as_object_mut()
            .unwrap()
            .remove("temp_flow_limit_upper");
        modified_input
            .get_mut("SpaceHeatSystem")
            .unwrap()
            .as_object_mut()
            .unwrap()
            .insert("unassigned radiators".into(), unassigned);

        let input: Input = serde_json::from_value(modified_input).unwrap();

        assert!(input.validate().is_err());
    }

    /// Return the wet heat source entries of a tank or space heating system dict.
    ///
    /// A tank holds a dict of heat sources keyed by name, of which only those referencing a
    /// HeatSourceWet carry temp_flow_limit_upper; a space heating system holds one HeatSource.
    fn heat_source_dicts(obj: &mut Map<String, JsonValue>) -> Vec<&mut Map<String, JsonValue>> {
        if ["StorageTank", "SmartHotWaterTank"]
            .contains(&obj.get("type").unwrap().as_str().unwrap())
        {
            return obj
                .get_mut("HeatSource")
                .unwrap()
                .as_object_mut()
                .unwrap()
                .values_mut()
                .filter_map(|v| {
                    (v.get("type").unwrap().as_str().unwrap() == "HeatSourceWet")
                        .then_some(v.as_object_mut().unwrap())
                })
                .collect();
        }

        vec![obj.get_mut("HeatSource").unwrap().as_object_mut().unwrap()]
    }

    /// Test edge cases where validation should pass regardless of configuration.
    #[rstest]
    fn test_validate_exhaust_air_heat_pump_ventilation_compatibility_edge_cases(
        baseline_demo_file_json: JsonValue,
    ) {
        // Test case 1: No heat pumps
        let mut modified_input = baseline_demo_file_json.clone();
        let modified_input_infiltration_ventilation = modified_input
            .get_mut("InfiltrationVentilation")
            .unwrap()
            .as_object_mut()
            .unwrap();
        modified_input_infiltration_ventilation.insert(
            "MechanicalVentilation".into(),
            json!({
                "mechvent1": create_ventilation_config(MechVentType::IntermittentMev)
            }),
        );
        let modified_input_control_node = modified_input
            .get_mut("Control")
            .unwrap()
            .as_object_mut()
            .unwrap();
        modified_input_control_node
            .insert("Intermittent_MEV_Control".into(), create_control_config());
        // should be ok
        let input: Result<Input, _> = serde_json::from_value(modified_input);
        let input = input.unwrap();
        assert!(input.validate().is_ok());

        // Test case 2: No mechanical ventilation
        let mut modified_input = baseline_demo_file_json.clone();
        let modified_input_obj = modified_input.as_object_mut().unwrap();
        modified_input_obj.insert(
            "HeatSourceWet".into(),
            create_heat_pump_config(HeatPumpSourceType::ExhaustAirMEV),
        );
        let infiltration_ventilation_node = modified_input
            .get_mut("InfiltrationVentilation")
            .unwrap()
            .as_object_mut()
            .unwrap();
        infiltration_ventilation_node.insert(
            "MechanicalVentilation".into(),
            json!({
                "mechvent1": create_ventilation_config(MechVentType::CentralisedContinuousMev)
            }),
        );
        let modified_input_control_node = modified_input
            .get_mut("Control")
            .unwrap()
            .as_object_mut()
            .unwrap();
        modified_input_control_node.insert(
            "Centralised_continuous_MEV_Control".into(),
            create_control_config(),
        );
        // should be ok
        let input: Result<Input, _> = serde_json::from_value(modified_input);
        let input = input.unwrap();
        assert!(input.validate().is_ok());
    }

    #[rstest]
    fn test_validate_tariff_data_time_series_step(mut baseline_demo_file_json: JsonValue) {
        baseline_demo_file_json["TariffData"] = json!({
            "start_day": 1,
            "time_series_step": 0.1,
            "prices": {},
        });

        let input: Result<Input, _> = serde_json::from_value(baseline_demo_file_json);
        let input = input.unwrap();
        assert!(input.validate().is_err());
    }

    #[rstest]
    #[case("heat_battery")]
    #[case("manual")]
    fn test_validate_heat_battery_control_logic_type_valid(
        baseline_demo_file_json: JsonValue,
        #[case] logic_type: &str,
    ) {
        let mut modified_input = baseline_demo_file_json;
        modified_input["HeatSourceWet"] = create_heat_battery_config();
        modified_input["Control"]["hb_charge_control"] =
            create_heat_battery_charge_control_config(logic_type);

        // should be ok
        let input: Result<Input, _> = serde_json::from_value(modified_input);
        let input = input.unwrap();
        input.validate().unwrap();
    }

    #[rstest]
    #[case("automatic")]
    #[case("celect")]
    #[case("hhrsh")]
    fn test_validate_heat_battery_control_logic_type_invalid(
        baseline_demo_file_json: JsonValue,
        #[case] logic_type: &str,
    ) {
        let mut modified_input = baseline_demo_file_json;
        modified_input["HeatSourceWet"] = create_heat_battery_config();
        modified_input["Control"]["hb_charge_control"] =
            create_heat_battery_charge_control_config(logic_type);

        let input: Result<Input, _> = serde_json::from_value(modified_input);
        let input = input.unwrap();
        assert!(input.validate().is_err());
    }

    #[rstest]
    #[case("automatic")]
    #[case("celect")]
    #[case("hhrsh")]
    #[case("manual")]
    /// Storage heater logic types are not restricted by the heat battery validator.
    fn test_validate_heat_battery_control_logic_type_storage_heater_unaffected(
        baseline_demo_file_json: JsonValue,
        #[case] logic_type: &str,
    ) {
        let mut modified_input = baseline_demo_file_json;
        modified_input["SpaceHeatSystem"] = json!({"main": create_elec_storage_heater_config()});
        modified_input["SpaceHeatSystem"]["main"]["ControlCharger"] = json!("esh_charge_control");
        modified_input["Control"]["esh_charge_control"] =
            create_storage_heater_charge_control_config(logic_type);

        // should be ok
        let input: Result<Input, _> = serde_json::from_value(modified_input);
        let input = input.unwrap();
        input.validate().unwrap();
    }

    fn assert_range_constraints<T>(valid_example: JsonValue, inputs: JsonValue)
    where
        T: DeserializeOwned + Validate + Debug,
    {
        let input_under_test = merge_json_onto_base(valid_example, &inputs);
        let input: Result<T, _> = serde_json::from_value(input_under_test);
        assert!(match input {
            Ok(input) => input.validate().is_err(),
            Err(_) => true,
        });
    }

    // tests for ControlMinMaxBase are unnecessary as shape is guaranteed by Rust type system

    mod time_series {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ApplianceGainsDetails {
                events: None,
                standby: None,
                energy_supply: Default::default(),
                gains_fraction: 0.0,
                load_shifting: None,
                priority: None,
                schedule: None,
                start_day: 12,
                time_series_step: 12.0,
            })
            .unwrap()
        }

        #[rstest(inputs,
            // don't need to check start_day is greater than zero as this is enforced by u32 type
            case::at_most_365(json!({"start_day": 366})),
            case::at_least_zero_time_series_step(json!({"time_series_step": 0})),
            case::at_most_24_time_series_step(json!({"time_series_step": 25.0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ApplianceGainsDetails>(valid_example, inputs);
        }
    }

    mod metadata {
        use super::*;

        #[test]
        fn test_validate_hem_core_version() {
            let metadata = InputMetadata {
                hem_core_version: "0.0".into(),
            };
            assert!(metadata.validate().is_err());
        }
    }

    mod appliance_gains_event {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ApplianceGainsEvent {
                duration: 7.,
                start: 6.,
                demand_w: 2000.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::demand_greater_than_zero(json!({"demand_W": 0})),
            case::duration_greater_than_zero(json!({"duration": 0})),
            case::start_at_least_zero(json!({"start": -1})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ApplianceGainsEvent>(valid_example, inputs);
        }
    }

    mod appliance_load_shifting {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ApplianceLoadShifting {
                control: None,
                priority: None,
                max_shift_hrs: 12.,
                demand_limit_weighted: 14.,
                weight_timeseries: vec![],
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::demand_limit_at_least_zero(json!({"demand_limit_weighted": -1})),
            case::max_shift_hrs_at_least_zero(json!({"max_shift_hrs": -1})),
            case::max_shift_hrs_at_most_24(json!({"max_shift_hrs": 25})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ApplianceLoadShifting>(valid_example, inputs);
        }
    }

    mod cold_water_source {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ColdWaterSourceDetails {
                start_day: 1,
                temperatures: vec![14.],
                time_series_step: 1.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::temperatures_at_least_zero(json!({"temperatures": [-1]})),
            case::temperatures_at_most_100(json!({"temperatures": [101]})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ColdWaterSourceDetails>(valid_example, inputs);
        }
    }

    mod electric_battery {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ElectricBattery {
                capacity: 1.,
                charge_discharge_efficiency_round_trip: 0.8,
                battery_age: 1.,
                minimum_charge_rate_one_way_trip: 0.001,
                maximum_charge_rate_one_way_trip: 1.5,
                maximum_discharge_rate_one_way_trip: 1.25,
                battery_location: BatteryLocation::Outside,
                grid_charging_possible: true,
                grid_exporting_possible: true,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::age_at_least_zero(json!({"battery_age": -1})),
            case::capacity_greater_than_zero(json!({"capacity": 0})),
            case::maximum_charge_rate_greater_than_zero(json!({"maximum_charge_rate_one_way_trip": 0})
            ),
            case::maximum_discharge_rate_greater_than_zero(json!({"maximum_discharge_rate_one_way_trip": 0})
            ),
            case::minimum_charge_rate_than_or_equal_to_zero(json!({"minimum_charge_rate_one_way_trip": -1})
            ),
            case::charge_discharge_efficiency_at_least_zero(json!({"charge_discharge_efficiency_round_trip": -1})
            ),
            case::charge_discharge_efficiency_at_most_one(json!({"charge_discharge_efficiency_round_trip": 2})
            ),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ElectricBattery>(valid_example, inputs);
        }
    }

    mod external_sensor_correlation {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ExternalSensorCorrelation {
                temperature: 15.,
                max_charge: 0.4,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::temperature_at_least_absolute_zero(json!({"temperature": -274})),
            case::max_charge_at_least_zero(json!({"max_charge": -1})),
            case::max_charge_at_most_one(json!({"max_charge": 2})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ExternalSensorCorrelation>(valid_example, inputs);
        }
    }

    mod fan_speed_data {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(FanSpeedData {
                temperature_diff: 10.,
                power_output: vec![],
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::power_output_at_least_zero(json!({"power_output": [-1]})),
            case::temperature_diff_greater_than_zero(json!({"temperature_diff": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<FanSpeedData>(valid_example, inputs);
        }
    }

    mod boiler {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(HeatPumpBoiler {
                energy_supply: "mains elec".into(),
                energy_supply_aux: "mains elec".into(),
                rated_power: 10.,
                efficiency_full_load: 1.,
                efficiency_part_load: 1.,
                boiler_location: HeatSourceLocation::Internal,
                modulation_load: 1.,
                electricity_circ_pump: 10.,
                electricity_part_load: 1.,
                electricity_full_load: 1.,
                electricity_standby: 10.,
                cost_schedule_hybrid: None,
                boiler_type: BoilerType::default(),
                pilot_light: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::efficiency_full_load_greater_than_zero(json!({"efficiency_full_load": 0})
            ),
            case::efficiency_full_load_at_most_one(json!({"efficiency_full_load": 2})
            ),
            case::efficiency_part_load_greater_than_zero(json!({"efficiency_part_load": 0})
            ),
            case::efficiency_part_load_at_most_one_point_zero_three(json!({"efficiency_part_load": 1.05})
            ),
            case::modulation_load_at_least_zero(json!({"modulation_load": -1})),
            case::modulation_load_at_most_one(json!({"modulation_load": 2})),
            case::electricity_circ_pump_at_least_zero(json!({"electricity_circ_pump": -1})
            ),
            case::electricity_full_load_at_least_zero(json!({"electricity_full_load": -1})
            ),
            case::electricity_part_load_at_least_zero(json!({"electricity_part_load": -1})
            ),
            case::electricity_standby_at_least_zero(json!({"electricity_standby": -0.1})
            ),
            case::rated_power_greater_than_zero(json!({"rated_power": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<HeatPumpBoiler>(valid_example, inputs);
        }

        #[rstest]
        /// Part-load efficiency of exactly 1.0 (100% gross) is accepted at the upper bound.
        fn test_efficiency_part_load_accepts_upper_bound(mut valid_example: JsonValue) {
            valid_example["efficiency_part_load"] = json!(1.0);

            let boiler: HeatPumpBoiler = serde_json::from_value(valid_example).unwrap();

            assert_eq!(boiler.efficiency_part_load, 1.0);
        }

        #[rstest]
        /// Part-load efficiency up to 1.03 is accepted, covering rounding in converted figures.
        fn test_efficiency_part_load_accepts_rounding_tolerance(mut valid_example: JsonValue) {
            valid_example["efficiency_part_load"] = json!(1.03);

            let boiler: HeatPumpBoiler = serde_json::from_value(valid_example).unwrap();

            assert_eq!(boiler.efficiency_part_load, 1.03);
        }
    }

    mod heat_source_wet {
        use super::*;

        mod heat_battery {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HeatBattery::Pcm {
                    energy_supply: "mains elec".into(),
                    temp_init: 25.,
                    electricity_circ_pump: 0.0600,
                    electricity_standby: 0.0244,
                    charging_config: PcmBatteryChargingConfiguration::RangeControl {
                        temp_min_useful: 0.,
                        heat_source: IndexMap::default(),
                        primary_pipework: None,
                    },
                    max_rated_losses: 0.22,
                    number_of_units: 1,
                    simultaneous_charging_and_discharging: true,
                    heat_storage_kj_per_k_above_phase_transition: 381.5,
                    heat_storage_kj_per_k_below_phase_transition: 305.2,
                    heat_storage_kj_per_k_during_phase_transition: 12317.,
                    phase_transition_temperature_upper: 59.,
                    phase_transition_temperature_lower: 57.,
                    max_temperature: 25.,
                    velocity_in_hex_tube_at_1_l_per_min_m_per_s: 0.035,
                    inlet_diameter_mm: 6.5,
                    a: 3.532,
                    b: 4.415,
                    flow_rate_l_per_min: 10.,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::inlet_diameter_mm_greater_than_zero(json!({"inlet_diameter_mm": 0})),
                case::flow_rate_l_per_min_greater_than_zero(json!({"flow_rate_l_per_min": 0})),
                case::heat_storage_kj_per_k_above_phase_transition_greater_than_zero(json!({"heat_storage_kJ_per_K_above_Phase_transition": 0})
                ),
                case::heat_storage_kj_per_k_below_phase_transition_greater_than_zero(json!({"heat_storage_kJ_per_K_below_Phase_transition": 0})
                ),
                case::heat_storage_kj_per_k_during_phase_transition_greater_than_zero(json!({"heat_storage_kJ_per_K_during_Phase_transition": 0})
                ),
                case::rated_charge_power_at_least_zero(json!({"temp_min_useful": null, "HeatSource": null, "primary_pipework": null, "ControlCharge": "control", "rated_charge_power": -1})
                ), // NB. needed a field tweak here to use other PcmBatteryChargingConfiguration variant in order to test `rated_charge_power`
                case::velocity_in_hex_tube_at_1_l_per_min_m_per_s_greater_than_zero(json!({"velocity_in_HEX_tube_at_1_l_per_min_m_per_s": 0})
                ),
                case::electricity_circ_pump_at_least_zero(json!({"electricity_circ_pump": -1})
                ),
                case::electricity_standby_greater_than_zero(json!({"electricity_standby": 0})
                ),
                case::max_rated_losses_greater_than_zero(json!({"max_rated_losses": 0})
                ),
                case::number_of_units_greater_than_zero(json!({"number_of_units": 0})),
                case::max_temperature_at_least_absolute_zero(json!({"max_temperature": -9999})
                ),
                case::phase_transition_temperature_upper_at_least_absolute_zero(json!({"phase_transition_temperature_upper": -9999})
                ),
                case::phase_transition_temperature_lower_at_least_absolute_zero(json!({"phase_transition_temperature_lower": -9999})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HeatBattery>(valid_example, inputs);
            }

            // NB. all test_valid_new_format_* in the upstream Python are redundant (they don't really test anything)

            #[rstest]
            /// Both legacy fields and HeatSource object should raise validation error.
            fn test_invalid_both_legacy_and_new_format(mut valid_example: JsonValue) {
                valid_example["HeatSource"] = json!({
                    "electric": {
                        "type": "DirectElectric",
                        "rated_charge_power": 20.0,
                        "Control": "ctrl",
                    }
                });

                assert!(serde_json::from_value::<HotWaterHeatSource>(valid_example).is_err());
            }

            #[rstest]
            /// Having neither ControlCharge fields nor HeatSource dict should raise validation error.
            fn test_invalid_neither_legacy_nor_new_format(mut valid_example: JsonValue) {
                // unlike upstream Python which copies out fields, taking approach of modifying known-good example so we know failures have the intended cause

                valid_example["HeatSource"] = json!(null);
                valid_example["ControlCharge"] = json!(null);
                valid_example["rated_charge_power"] = json!(null);
                valid_example["temp_min_useful"] = json!(null);

                assert!(serde_json::from_value::<HotWaterHeatSource>(valid_example).is_err());
            }

            #[rstest]
            /// ControlCharge mode with missing rated_charge_power should fail.
            fn test_invalid_legacy_missing_rated_charge_power(mut valid_example: JsonValue) {
                valid_example["rated_charge_power"] = json!(null);

                assert!(serde_json::from_value::<HotWaterHeatSource>(valid_example).is_err());
            }

            #[rstest]
            /// ControlCharge mode with rated_charge_power but missing ControlCharge should fail.
            fn test_invalid_missing_control_charge(mut valid_example: JsonValue) {
                valid_example["ControlCharge"] = json!(null);

                assert!(serde_json::from_value::<HotWaterHeatSource>(valid_example).is_err());
            }

            #[rstest]
            /// HeatSource mode with missing temp_min_useful should fail (field is required).
            fn test_invalid_heat_source_missing_temp_min_useful(mut valid_example: JsonValue) {
                valid_example["temp_min_useful"] = json!(null);
                valid_example["HeatSource"] = json!({
                    "electric": {
                        "type": "DirectElectric",
                        "rated_charge_power": 20.0,
                        "Control": "ctrl",
                    }
                });

                assert!(serde_json::from_value::<HotWaterHeatSource>(valid_example).is_err());
            }

            #[rstest]
            /// Setting primary_pipework without HeatSource should fail.
            fn test_invalid_primary_pipework_without_heat_source(mut valid_example: JsonValue) {
                valid_example["HeatSource"] = json!(null);
                valid_example["primary_pipework"] = json!([
                    {
                        "external_diameter_mm": 22,
                        "insulation_thermal_conductivity": 0.035,
                        "insulation_thickness_mm": 25,
                        "internal_diameter_mm": 20,
                        "length": 5,
                        "location": "internal",
                        "pipe_contents": "water",
                        "surface_reflectivity": false,
                    }
                ]);

                assert!(serde_json::from_value::<HotWaterHeatSource>(valid_example).is_err());
            }
        }

        mod hiu {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HeatSourceWetDetails::Hiu {
                    energy_supply: "mains elec".into(),
                    power_max: 3.0,
                    hiu_daily_loss: 0.8,
                    building_level_distribution_losses: 62.,
                    power_circ_pump: None,
                    power_aux: None,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::power_max_greater_than_zero(json!({"power_max": 0})),
                case::hiu_daily_loss_greater_than_zero(json!({"HIU_daily_loss": 0})),
                case::building_level_distribution_losses_at_least_zero(json!({"building_level_distribution_losses": -1})
                ),
                case::power_circ_pump_at_least_zero(json!({"power_circ_pump": -1})),
                case::power_aux_greater_than_zero(json!({"power_aux": 0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HeatSourceWetDetails>(valid_example, inputs);
            }
        }

        mod heat_pump {
            use super::*;

            #[fixture]
            fn valid_heat_pump() -> JsonValue {
                serde_json::to_value(HeatSourceWetDetails::HeatPump {
                    buffer_tank: None,
                    energy_supply: "mains elec".into(),
                    energy_supply_heat_network: None,
                    mechanical_ventilation: None,
                    backup_control_type: HeatPumpBackupControlType::TopUp,
                    boiler: None,
                    eahp_mixed_max_temp: Some(10.),
                    eahp_mixed_min_temp: Some(10.),
                    min_modulation_rate_20: None,
                    min_modulation_rate_35: None,
                    min_modulation_rate_55: None,
                    min_temp_diff_flow_return_for_hp_to_operate: 1.,
                    modulating_control: true,
                    power_crankcase_heater: 0.01,
                    power_heating_circ_pump: 0.015,
                    power_heating_warm_air_fan: Some(0.015),
                    power_max_backup: Some(3.0),
                    power_off: 0.015,
                    power_source_circ_pump: 0.010,
                    power_standby: 0.015,
                    sink_type: HeatPumpSinkType::Water,
                    source_type: HeatPumpSourceType::ExhaustAirMixed,
                    temp_distribution_heat_network: Some(10.),
                    temp_lower_operating_limit: -5.,
                    temp_return_feed_max: Some(70.),
                    test_data_en14825: vec![],
                    time_constant_onoff_operation: 140.,
                    time_delay_backup: Some(0.5),
                    var_flow_temp_ctrl_during_test: true,
                })
                .unwrap()
            }

            #[fixture]
            fn valid_boiler() -> HeatPumpBoiler {
                HeatPumpBoiler {
                    energy_supply: "mains_gas".into(),
                    energy_supply_aux: "mains_elec".into(),
                    rated_power: 6.0,
                    efficiency_full_load: 0.9,
                    efficiency_part_load: 0.7,
                    boiler_location: HeatSourceLocation::Internal,
                    modulation_load: 0.0,
                    electricity_circ_pump: 0.0,
                    electricity_part_load: 0.1,
                    electricity_full_load: 0.2,
                    electricity_standby: 0.01,
                    cost_schedule_hybrid: None,
                    boiler_type: BoilerType::default(),
                    pilot_light: None,
                }
            }

            #[rstest(inputs,
                case::eahp_mixed_max_temp_at_least_absolute_zero(json!({"eahp_mixed_max_temp": -274})
                ),
                case::eahp_mixed_min_temp_at_least_absolute_zero(json!({"eahp_mixed_min_temp": -274})
                ),
                case::temp_distribution_heat_network_greater_than_zero(json!({"temp_distribution_heat_network": 0})
                ),
                case::temp_lower_operating_limit_at_least_absolute_zero(json!({"temp_lower_operating_limit": -274})
                ),
                case::temp_return_feed_max_greater_than_zero(json!({"temp_return_feed_max": 0})
                ),
                case::min_modulation_rate_20_at_least_zero(json!({"min_modulation_rate_20": -1})),
                case::min_modulation_rate_20_at_most_one(json!({"min_modulation_rate_20": 2})),
                case::min_modulation_rate_35_at_least_zero(json!({"min_modulation_rate_35": -1})),
                case::min_modulation_rate_35_at_most_one(json!({"min_modulation_rate_35": 2})),
                case::min_modulation_rate_55_at_least_zero(json!({"min_modulation_rate_55": -1})),
                case::min_modulation_rate_55_at_most_one(json!({"min_modulation_rate_55": 2})),
                case::power_crankcase_heater_at_least_zero(json!({"power_crankcase_heater": -1})),
                case::power_heating_circ_pump_at_least_zero(json!({"power_heating_circ_pump": -1})),
                case::power_heating_warm_air_fan_at_least_zero(json!({"power_heating_warm_air_fan": -1})
                ),
                case::power_max_backup_greater_than_zero(json!({"power_max_backup": 0})),
                case::power_off_at_least_zero(json!({"power_off": -1})),
                case::power_source_circ_pump_at_least_zero(json!({"power_source_circ_pump": -1})),
                case::power_standby_at_least_zero(json!({"power_standby": -0.1})),
                case::time_constant_onoff_operation_greater_than_zero(json!({"time_constant_onoff_operation": 0})
                ),
                case::time_delay_backup_at_least_zero(json!({"time_delay_backup": -1})),
            )]
            fn test_validate_range_constraints(valid_heat_pump: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HeatSourceWetDetails>(valid_heat_pump, inputs);
            }

            #[rstest]
            #[case(json!({
                "boiler": null,
                "backup_ctrl_type": "TopUp",
                "power_max_backup": 3.0,
                "time_delay_backup": 0.5,
            }), true, None)]
            #[case(json!({
                "boiler": null,
                "backup_ctrl_type": "Substitute",
                "power_max_backup": 3.0,
                "time_delay_backup": 0.5,
            }), true, None)]
            #[case(json!({
                "boiler": true,
                "backup_ctrl_type": "TopUp",
                "power_max_backup": null,
                "time_delay_backup": 0.5,
            }), true, None)]
            #[case(json!({
                "boiler": true,
                "backup_ctrl_type": "Substitute",
                "power_max_backup": null,
                "time_delay_backup": 0.5,
            }), true, None)]
            #[case(json!({
                "boiler": null,
                "backup_ctrl_type": "None",
                "power_max_backup": 3.0,
                "time_delay_backup": 0.5,
            }), false, "power_max_backup can not be set if backup_ctrl_type is 'None'.".into())]
            #[case(json!({
                "boiler": true,
                "backup_ctrl_type": "None",
                "power_max_backup": null,
                "time_delay_backup": 0.5,
            }), false, "boiler can not be set if backup_ctrl_type is 'None'.".into())]
            #[case(json!({
                "boiler": null,
                "backup_ctrl_type": "TopUp",
                "power_max_backup": 3.0,
                "time_delay_backup": null,
            }), false, "time_delay_backup is required if backup_ctrl_type is set.".into())]
            #[case(json!({
                "boiler": true,
                "backup_ctrl_type": "None",
                "power_max_backup": 3.0,
                "time_delay_backup": 0.5,
            }), false, "power_max_backup and boiler can not both be set.".into())]
            #[case(json!({
                "boiler": null,
                "backup_ctrl_type": "TopUp",
                "power_max_backup": null,
                "time_delay_backup": 0.5,
            }), false, "Either power_max_backup or boiler is required if backup_ctrl_type is set.".into()
            )]
            fn test_validate_backup_configuration(
                #[case] mut inputs: JsonValue,
                #[case] valid: bool,
                #[case] exception_match: Option<&str>,
                mut valid_heat_pump: JsonValue,
                valid_boiler: HeatPumpBoiler,
            ) {
                if let JsonValue::Bool(true) = inputs["boiler"] {
                    inputs["boiler"] = serde_json::to_value(valid_boiler).unwrap();
                }
                valid_heat_pump
                    .as_object_mut()
                    .unwrap()
                    .extend(inputs.as_object().unwrap().to_owned());
                if valid {
                    let heat_pump = serde_json::from_value::<HeatSourceWetDetails>(valid_heat_pump);
                    assert!(heat_pump.is_ok());
                    assert!(heat_pump.unwrap().validate().is_ok());
                } else {
                    assert!(
                        serde_json::from_value::<HeatSourceWetDetails>(valid_heat_pump).is_ok_and(
                            |heat_pump| {
                                if let Err(e) = heat_pump.validate() {
                                    e.to_string().contains(exception_match.unwrap())
                                } else {
                                    panic!("Validation of heat pump was expected to fail.")
                                }
                            }
                        )
                    );
                }
            }
        }
    }

    mod hot_water_source {
        use super::*;

        mod combi_boiler_two_profiles {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterSourceDetails::CombiBoiler {
                    cold_water_source: "cold water source".into(),
                    heat_source_wet: "heat source wet".into(),
                    combi_type_specific_details: CombiTypeSpecificDetails::Instantaneous,
                    separate_dhw_tests: BoilerHotWaterTest::MOnly,
                    rejected_energy_1: 0.005,
                    storage_loss_factor_1: Some(1.88),
                    storage_loss_factor_2: None,
                    rejected_factor_3: None,
                    setpoint_temp: 10.,
                    daily_hw_usage: 120.,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::storage_loss_factor_2_invalid_input_for_combis_tested_to_one_profile_or_not_tested(json!({"storage_loss_factor_2": 2.3})
                ),
                case::rejected_factor_3_invalid_input_for_combis_tested_to_one_profile_or_not_tested(json!({"rejected_factor_3": 0.0001})
                ),
                // case::combi_keep_hot_fuel_invalid_input_for_instantaneous_combi_type(json!({"combi_keep_hot_fuel": "Mixed"})), // these cases are fine to ignore - the existence of the field won't trigger an error but will be ignored by serde deserialization
                // case::keep_hot_test_hours_invalid_input_for_instantaneous_combi_type(json!({"keep_hot_test_hours": "12"})), // as line above
                // case::combi_storage_loss_in_test_invalid_input_for_instantaneous_combi_type(json!({"combi_storage_loss_in_test": true})), // as above
                // case::store_volume_in_test_invalid_input_for_instantaneous_combi_type(json!({"store_volume": 25})), // as above
                // case::control_keep_hot_in_test_invalid_input_for_instantaneous_combi_type(json!({"Control_keep_hot": "test"})), // as above
                case::loss_factors_r1_and_f1_required_when_testing_to_profile_m_or_not_tested(json!({"storage_loss_factor_1": null})
                ),
                case::daily_hw_usage_greater_than_zero(json!({"daily_HW_usage": 0})),
                case::rejected_energy_1_at_least_zero(json!({"rejected_energy_1": -0.1})),
                case::storage_loss_factor_1_at_least_zero(json!({"storage_loss_factor_1": -0.1})),
                case::storage_loss_factor_2_at_least_zero(json!({"storage_loss_factor_2": -0.1})),
                case::setpoint_temp_at_least_zero(json!({"setpoint_temp": -9999})),
                case::setpoint_temp_at_most_a_hundred(json!({"setpoint_temp": 101})),
                case::storage_loss_factor_2_invalid_input_for_combis(json!({"storage_loss_factor_2": 2.3})
                ),
                case::rejected_factor_3_invalid_input_for_combis(json!({"rejected_factor_3": 0.0001})
                ),
                case::factor_1_required_when_combi_boiler_is_profile_m(json!({"storage_loss_factor_1": null})
                ),
                case::input_at_least_zero(json!({
                    "separate_DHW_tests": "M&L",
                    "rejected_factor_3": 0.0002,
                    "storage_loss_factor_1": null,
                    "storage_loss_factor_2": -0.1,
                })), // this test is likely misnamed, but follows upstream message in Python
                case::storage_loss_factor_1_invalid_input_for_combis(json!({
                    "separate_DHW_tests": "M&L",
                    "rejected_factor_3": 0.0002,
                    "storage_loss_factor_2": 1.67,
                })),
                case::loss_factors_r1_f2_and_f3_required_when_combi_tested_to_two_profiles(json!({
                    "separate_DHW_tests": "M&L",
                    "rejected_factor_3": 0.0002,
                    "storage_loss_factor_1": null,
                })),
                case::keep_hot_fuel_and_test_hours_required_for_keep_hot_combi(json!({
                    "combi_boiler_type": "KeepHot",
                    "combi_keep_hot_fuel": "Mixed",
                    "keep_hot_test_hours": null,
                })),
                case::storage_volume_and_heat_loss_required_for_storage_combi(json!({
                    "combi_boiler_type": "Storage",
                    "combi_storage_loss_in_test": true,
                    "store_volume": null,
                })),
                // case::control_keep_hot_invalid_input_for_storage_combi_type(json!({
                //     "combi_boiler_type": "Storage",
                //     "combi_storage_loss_in_test": true,
                //     "store_volume": 23,
                //     "Control_keep_hot": "test",
                // })), // // this case is fine to ignore - the existence of the extra field won't trigger an error but will be ignored by serde deserialization
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterSourceDetails>(valid_example, inputs);
            }
        }

        mod hui {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterSourceDetails::Hiu {
                    cold_water_source: "cold water source".into(),
                    heat_source_wet: "heat source wet".into(),
                    setpoint_temp: None,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::setpoint_temp_at_least_zero(json!({"setpoint_temp": -9999})),
                case::setpoint_temp_at_most_a_hundred(json!({"setpoint_temp": 101})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterSourceDetails>(valid_example, inputs);
            }
        }

        mod point_of_use {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterSourceDetails::PointOfUse {
                    efficiency: 1.,
                    energy_supply: "mains elec".into(),
                    cold_water_source: "cold water source".into(),
                    setpoint_temp: 25.,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::efficiency_should_not_be_less_than_one(json!({"efficiency": 0})),
                case::efficiency_should_not_be_greater_than_one(json!({"efficiency": 2})),
                case::setpoint_temp_at_least_zero(json!({"setpoint_temp": -9999})),
                case::setpoint_temp_at_most_a_hundred(json!({"setpoint_temp": 101})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterSourceDetails>(valid_example, inputs);
            }
        }

        mod storage_tank {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterSourceDetails::StorageTank {
                    details: StorageTankDetails {
                        cold_water_source: "cold water source".into(),
                        heat_source: IndexMap::from([(
                            "hp".into(),
                            HotWaterHeatSource::ServiceWaterRegular {
                                name: "hp".into(),
                                temp_flow_limit_upper: Some(65.),
                                controls: ControlReferences::Bounded {
                                    control_min: "min_temp".into(),
                                    control_max: "setpoint_temp_max".into(),
                                }
                                .into(),
                                heater_position: 0.1,
                                thermostat_position: Some(0.33),
                            },
                        )]),
                        daily_losses: 10.,
                        heat_exchanger_surface_area: None,
                        init_temp: 10.,
                        primary_pipework: None,
                        volume: 100.,
                    },
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::init_temp_at_least_zero(json!({"init_temp": -2})),
                case::init_temp_at_most_a_hundred(json!({"init_temp": 101})),
                case::daily_losses_greater_than_zero(json!({"daily_losses": 0})),
                case::heat_exchanger_surface_area_greater_than_zero(json!({"heat_exchanger_surface_area": 0})
                ),
                case::volume_greater_than_zero(json!({"volume": 0})),
                case::only_one_wet_heat_source_on_storage_tank(json!({
                    "HeatSource": {
                        "hp": {
                            "type": "HeatSourceWet",
                            "name": "hp",
                            "temp_flow_limit_upper": 65,
                            "Controlmin": "min_temp",
                            "Controlmax": "setpoint_temp_max",
                            "heater_position": 0.1,
                            "thermostat_position": 0.33,
                        },
                        "hp2": {
                            "type": "HeatSourceWet",
                            "name": "hp",
                            "temp_flow_limit_upper": 65,
                            "Controlmin": "min_temp",
                            "Controlmax": "setpoint_temp_max",
                            "heater_position": 0.5,
                            "thermostat_position": 0.6,
                        },
                    }
                })),
                case::thermostat_position_less_than_one(json!({"HeatSource": immersion_heater_sources(&[("immersion", 0.1, 1.0)])}))
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterSourceDetails>(valid_example, inputs);
            }

            #[rstest]
            fn test_integral_tank_forbids_heat_exchanger_area(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = hw_only_heat_pump_source(true.into(), Some(None));
                modified_input["heat_exchanger_surface_area"] = 1.2.into();

                let tank: HotWaterSourceDetails = serde_json::from_value(modified_input).unwrap();

                assert!(tank.validate().is_err());
            }

            #[rstest]
            fn test_integral_tank_allows_omitted_heat_exchanger_area(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = hw_only_heat_pump_source(true.into(), Some(None));

                let tank: HotWaterSourceDetails = serde_json::from_value(modified_input).unwrap();

                assert!(matches!(
                    tank,
                    HotWaterSourceDetails::StorageTank {
                        details: StorageTankDetails {
                            heat_exchanger_surface_area: None,
                            ..
                        },
                    }
                ));
            }

            #[rstest]
            fn test_separate_tank_requires_heat_exchanger_area(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = hw_only_heat_pump_source(None, Some(None));

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();
                assert!(tank.validate().is_err());
            }

            #[rstest]
            /// A separate tank with a declared exchanger area is accepted.
            fn test_separate_tank_accepts_heat_exchanger_area(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = hw_only_heat_pump_source(None, Some(None));
                modified_input["heat_exchanger_surface_area"] = json!(1.2);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();
                assert!(matches!(
                    tank,
                    HotWaterSourceDetails::StorageTank {
                        details: StorageTankDetails {
                            heat_exchanger_surface_area: Some(1.2),
                            ..
                        },
                    }
                ));
            }

            // test_solar_thermal_declaring_a_thermostat_position_rejected is unnecessary as a solar thermal system variant does not declare a thermostat position
            // so anything sent (if it made it past a schema check) would just be ignored

            #[rstest]
            /// A solar thermal system is accepted with no thermostat position.
            fn test_solar_thermal_omitting_a_thermostat_position_accepted(
                valid_example: JsonValue,
            ) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = solar_thermal_source(None, None);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input);
                assert!(tank.is_ok());
            }

            #[rstest]
            /// A storage tank switches on the thermostat layer, so the position is required.
            fn test_omitted_thermostat_position_rejected(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = hw_only_heat_pump_source(Some(true), Some(None));

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                assert!(tank.validate().is_err());
            }

            #[rstest]
            /// A heat source that declares the thermostat position is accepted.
            fn test_declared_thermostat_position_accepted(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = hw_only_heat_pump_source(Some(true), None);
                modified_input["heat_exchanger_surface_area"] = json!(null);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                if let HotWaterSourceDetails::StorageTank {
                    details: StorageTankDetails { heat_source, .. },
                } = tank
                {
                    assert!(heat_source["heat pump"].thermostat_position() == Some(0.66));
                } else {
                    panic!("Unexpected hot water source type");
                }
            }

            #[rstest]
            /// A thermostat below its own heater never registers the heat delivered.
            fn test_thermostat_below_its_own_heater_rejected(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = immersion_heater_sources(&[("immersion", 0.9, 0.3)]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                assert!(tank.validate().is_err());
            }

            #[rstest]
            /// A thermostat a fraction below its heater still lands in a lower layer.
            ///
            /// The positions are declared rather than calculated, so they are compared
            /// directly: against a heater at 0.25, a thermostat at 0.24999999995 sits in layer 5
            /// of a 24 layer tank where the heater sits in layer 6.
            fn test_thermostat_marginally_below_its_own_heater_rejected(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] =
                    immersion_heater_sources(&[("immersion", 0.25, 0.24999999995)]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();
                assert!(tank.validate().is_err());
            }

            #[rstest]
            /// A thermostat at the same height as its own heater is accepted.
            fn test_thermostat_level_with_its_own_heater_accepted(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = immersion_heater_sources(&[("immersion", 0.5, 0.5)]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                if let HotWaterSourceDetails::StorageTank {
                    details: StorageTankDetails { heat_source, .. },
                } = tank
                {
                    assert_eq!(heat_source["immersion"].thermostat_position(), Some(0.5));
                } else {
                    panic!("Expected a storage tank");
                }
            }

            #[rstest]
            /// Two heat sources at one heater position have no defined firing order.
            fn test_shared_heater_position_rejected(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] =
                    immersion_heater_sources(&[("immersion1", 0., 0.), ("immersion2", 0., 0.)]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                assert!(tank.validate().is_err())
            }

            #[rstest]
            /// A higher heater with a lower thermostat than a lower heater is rejected.
            ///
            /// The upper heat source is listed first, so the check does not rest on input order.
            fn test_thermostats_in_reverse_order_of_heaters_rejected(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] =
                    immersion_heater_sources(&[("upper", 0.5, 0.5), ("lower", 0.1, 0.6)]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                assert!(tank.validate().is_err())
            }

            #[rstest]
            /// Thermostats a fraction out of order are rejected, as positions compare directly.
            fn test_thermostats_marginally_in_reverse_order_of_heaters_rejected(
                valid_example: JsonValue,
            ) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = immersion_heater_sources(&[
                    ("lower", 0.1, 0.33000000005),
                    ("upper", 0.2, 0.33),
                ]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                assert!(tank.validate().is_err());
            }

            #[rstest]
            /// Heat sources at different heater positions with level thermostats are accepted.
            fn test_heat_sources_at_distinct_heater_positions_accepted(valid_example: JsonValue) {
                let mut modified_input = valid_example;
                modified_input["HeatSource"] = immersion_heater_sources(&[
                    ("immersion1", 0.0, 0.33),
                    ("immersion2", 0.1, 0.33),
                ]);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                if let HotWaterSourceDetails::StorageTank {
                    details: StorageTankDetails { heat_source, .. },
                } = tank
                {
                    assert_eq!(
                        heat_source
                            .values()
                            .map(|source| source.heater_position())
                            .collect::<Vec<_>>(),
                        vec![0.0, 0.1]
                    );
                } else {
                    panic!("Expected a storage tank");
                }
            }

            #[rstest]
            /// A solar heat exchanger is ordered by its heater position.
            ///
            /// The solar heat exchanger at 0.3 sits above the immersion heater at 0.1 but below
            /// that heater's thermostat at 0.5.
            fn test_solar_heat_exchanger_between_heater_and_its_thermostat_rejected(
                valid_example: JsonValue,
            ) {
                let mut modified_input = valid_example;
                let mut heat_source = solar_thermal_source(Some(0.3), None);
                let heat_source = heat_source.as_object_mut().unwrap();
                heat_source.append(
                    immersion_heater_sources(&[("immersion", 0.1, 0.5)])
                        .as_object_mut()
                        .unwrap(),
                );
                modified_input["HeatSource"] = json!(heat_source);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();
                assert!(tank.validate().is_err());
            }

            #[rstest]
            /// A solar heat exchanger below another heater and its thermostat is accepted.
            fn test_solar_heat_exchanger_below_other_heat_sources_accepted(
                valid_example: JsonValue,
            ) {
                let mut modified_input = valid_example;
                let mut heat_source = solar_thermal_source(Some(0.08), None);
                let heat_source = heat_source.as_object_mut().unwrap();
                heat_source.append(
                    immersion_heater_sources(&[("immersion", 0.5, 0.6)])
                        .as_object_mut()
                        .unwrap(),
                );
                modified_input["HeatSource"] = json!(heat_source);

                let tank = serde_json::from_value::<HotWaterSourceDetails>(modified_input).unwrap();

                if let HotWaterSourceDetails::StorageTank {
                    details: StorageTankDetails { heat_source, .. },
                } = tank
                {
                    assert_eq!(
                        heat_source
                            .values()
                            .map(|source| source.heater_position())
                            .collect::<Vec<_>>(),
                        vec![0.08, 0.5]
                    );
                } else {
                    panic!("Expected a storage tank");
                }
            }
        }
    }

    mod mechanical_ventilation_ductwork {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(MechanicalVentilationDuctwork {
                cross_section_shape: DuctShape::Circular,
                duct_perimeter_mm: None,
                internal_diameter_mm: None,
                external_diameter_mm: None,
                length: 100.,
                insulation_thermal_conductivity: 0.8,
                insulation_thickness_mm: 20.,
                reflective: true,
                duct_type: DuctType::Exhaust,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::duct_perimeter_mm_greater_than_zero(json!({"duct_perimeter_mm": 0})),
            case::external_diameter_mm_greater_than_zero(json!({"external_diameter_mm": 0})),
            case::insulation_thermal_conductivity_greater_than_zero(json!({"insulation_thermal_conductivity": 0})
            ),
            case::internal_diameter_mm_greater_than_zero(json!({"internal_diameter_mm": 0})),
            case::length_greater_than_zero(json!({"length": 0})),
            case::insulation_thickness_mm_greater_than_zero(json!({"insulation_thickness_mm": -1})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<MechanicalVentilationDuctwork>(valid_example, inputs);
        }
    }

    mod other_water_use {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(OtherWaterUse {
                flowrate: 10.,
                cold_water_source: "cold water source".into(),
                hot_water_source: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::flowrate_greater_than_zero(json!({"flowrate": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<OtherWaterUse>(valid_example, inputs);
        }
    }

    mod schedule_repeater {
        use super::*;
        use crate::core::schedule::input::{
            ScheduleRepeater, ScheduleRepeaterEntry, ScheduleRepeaterValue,
        };

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ScheduleRepeater {
                repeat: 10,
                value: ScheduleRepeaterValue::Entry(ScheduleRepeaterEntry::<()>::Null(())),
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::repeat_at_least_one(json!({"repeat": -1})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ScheduleRepeater<()>>(valid_example, inputs);
        }
    }

    // separate tests for different ScheduleRepeater variants are not needed

    mod shower {
        use super::*;

        mod mixer {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(Shower::MixerShower {
                    flowrate: 10.,
                    cold_water_source: "cold water source".into(),
                    hot_water_source: None,
                    wwhrs_config: Option::default(),
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::flowrate_greater_than_zero(json!({"flowrate": 0})),
                case::wwhrs_configuration_not_provided_when_wwhrs_not_provided(json!({"WWHRS": null, "WWHRS_configuration": "A"})
                )
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<Shower>(valid_example, inputs);
            }
        }

        mod instant_electric {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(Shower::InstantElectricShower {
                    rated_power: 5.,
                    cold_water_source: "cold water source".into(),
                    energy_supply: "mains elec".into(),
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::rated_power_greater_than_zero(json!({"rated_power": 0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<Shower>(valid_example, inputs);
            }
        }
    }

    mod smart_appliance_battery {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            let base_map = IndexMap::from([("test".into(), vec![0.1, 0.2, 0.3, 0.4])]);

            serde_json::to_value(SmartApplianceBattery {
                battery_state_of_charge: base_map.clone(),
                energy_into_battery_from_generation: base_map.clone(),
                energy_into_battery_from_grid: base_map.clone(),
                energy_out_of_battery: base_map.clone(),
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::battery_state_of_change_at_least_one_map_item(json!({"battery_state_of_charge": {}})
            ),
            case::battery_state_of_change_at_least_one_list_item(json!({"battery_state_of_charge": {"_unmet_demand": []}})
            ),
            case::battery_state_of_change_each_at_most_one(json!({"battery_state_of_charge": {"_unmet_demand": [0, 1, 2, -1]}})
            ),
            case::battery_state_of_change_each_at_least_zero(json!({"battery_state_of_charge": {"_unmet_demand": [0, 0.1, 0.2, -1]}})
            ),
            case::energy_into_battery_from_generation_at_least_one_map_item(json!({"energy_into_battery_from_generation": {}})
            ),
            case::energy_into_battery_from_generation_at_least_one_list_item(json!({"energy_into_battery_from_generation": {"_unmet_demand": []}})
            ),
            case::energy_into_battery_from_grid_at_least_one_map_item(json!({"energy_into_battery_from_grid": {}})
            ),
            case::energy_into_battery_from_grid_at_least_one_list_item(json!({"energy_into_battery_from_grid": {"_unmet_demand": []}})
            ),
            case::energy_out_of_battery_at_least_one_map_item(json!({"energy_out_of_battery": {}})),
            case::energy_out_of_battery_at_least_one_list_item(json!({"energy_out_of_battery": {"_unmet_demand": []}})
            ),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<SmartApplianceBattery>(valid_example, inputs);
        }
    }

    mod smart_appliance_control {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            let base_map = IndexMap::from([("test".into(), vec![0.1, 0.2, 0.3, 0.4])]);

            serde_json::to_value(SmartApplianceControlDetails {
                appliances: vec![],
                battery_24hr: SmartApplianceBattery {
                    battery_state_of_charge: base_map.clone(),
                    energy_into_battery_from_generation: base_map.clone(),
                    energy_into_battery_from_grid: base_map.clone(),
                    energy_out_of_battery: base_map.clone(),
                },
                non_appliance_demand_24hr: IndexMap::from([("test".into(), vec![1., 2., 3., 4.])]),
                power_timeseries: IndexMap::from([("test".into(), vec![1., 2., 3., 4.])]),
                time_series_step: 1.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::non_appliance_demand_24hr_at_least_one_list_item(json!({"non_appliance_demand_24hr": {"_unmet_demand": []}})
            ),
            case::power_timeseries_at_least_one_list_item(json!({"power_timeseries": {"_unmet_demand": []}})
            ),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<SmartApplianceControlDetails>(valid_example, inputs);
        }
    }

    mod space_heat_system_heat_source {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(SpaceHeatSystemHeatSource {
                name: "test".into(),
                temp_flow_limit_upper: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::temp_flow_limit_upper_greater_than_zero(json!({"temp_flow_limit_upper": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<SpaceHeatSystemHeatSource>(valid_example, inputs);
        }
    }

    mod thermal_bridging_linear {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ThermalBridgingDetails::Linear {
                linear_thermal_transmittance: 0.9,
                length: 10.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::length_greater_than_zero(json!({"length": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ThermalBridgingDetails>(valid_example, inputs);
        }
    }

    mod vent {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(Vent {
                mid_height_air_flow_path: 1.3,
                area_cm2: 120.,
                pressure_difference_ref: 3.4,
                orientation360: 123.0.into(),
                pitch: 45.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::area_cm2_greater_than_zero(json!({"area_cm2": 0})),
            case::mid_height_air_flow_path_greater_than_zero(json!({"mid_height_air_flow_path": 0})
            ),
            case::orientation360_at_least_zero(json!({"orientation360": -1})),
            case::orientation360_at_most_360(json!({"orientation360": 361})),
            case::pitch_at_least_zero(json!({"pitch": -1})),
            case::pitch_at_most_one(json!({"pitch": 181})),
            case::pressure_difference_ref_greater_than_zero(json!({"pressure_difference_ref": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<Vent>(valid_example, inputs);
        }
    }

    mod ventilation_leaks {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(VentilationLeaks {
                ventilation_zone_height: 6.,
                test_pressure: 50.,
                test_result: 1.2,
                env_area: 220.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::env_area_greater_than_zero(json!({"env_area": 0})),
            case::test_pressure_greater_than_zero(json!({"test_pressure": 0})),
            case::test_result_greater_than_zero(json!({"test_result": 0})),
            case::ventilation_zone_height_greater_than_zero(json!({"ventilation_zone_height": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<VentilationLeaks>(valid_example, inputs);
        }
    }

    mod water_heating_event {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(WaterHeatingEvent {
                start: 1.,
                duration: None,
                volume: None,
                temperature: 12.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::duration_greater_than_zero(json!({"duration": 0})),
            case::start_at_least_zero(json!({"start": -1})),
            case::volume_greater_than_zero(json!({"volume": 0})),
            case::temperature_at_least_zero(json!({"temperature": -1})),
            case::temperature_at_most_a_hundred(json!({"temperature": 101})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<WaterHeatingEvent>(valid_example, inputs);
        }
    }

    mod water_pipework {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(WaterPipework {
                location: WaterPipeworkLocation::Internal,
                internal_diameter_mm: 25.,
                external_diameter_mm: 27.,
                length: 10.,
                insulation_thermal_conductivity: 1.3,
                insulation_thickness_mm: 34.,
                surface_reflectivity: false,
                pipe_contents: PipeworkContents::Water,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::external_diameter_mm_greater_than_zero(json!({"external_diameter_mm": 0})),
            case::insulation_thermal_conductivity_greater_than_zero(json!({"insulation_thermal_conductivity": 0})
            ),
            case::internal_diameter_mm_greater_than_zero(json!({"internal_diameter_mm": 0})),
            case::insulation_thickness_mm_at_least_zero(json!({"insulation_thickness_mm": -1})),
            case::length_greater_than_zero(json!({"length": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<WaterPipework>(valid_example, inputs);
        }
    }

    mod water_pipework_simple {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(WaterPipeworkSimple {
                location: WaterPipeworkLocation::External,
                internal_diameter_mm: 25.,
                length: 10.,
                external_diameter_mm: None,
                insulation_thermal_conductivity: None,
                insulation_thickness_mm: None,
                surface_reflectivity: None,
                pipe_contents: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::internal_diameter_mm_greater_than_zero(json!({"internal_diameter_mm": 0})),
            case::length_greater_than_zero(json!({"length": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<WaterPipeworkSimple>(valid_example, inputs);
        }
    }

    mod wet_emitter {
        use super::*;

        mod radiator {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(WetEmitter::Radiator {
                    exponent: 1.2,
                    frac_convective: 0.9,
                    length_based_fields: LengthBasedRadiatorFields::NoLength {
                        constant: 1.2,
                        thermal_mass: None,
                    },
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::c_greater_than_zero(json!({"c": 0})),
                case::n_greater_than_zero(json!({"n": 0})),
                case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
                case::frac_convective_at_most_one(json!({"frac_convective": 2})),
                case::length_greater_than_zero(json!({"c": null, "length": 0, "c_per_m": 1})),
                case::c_per_m_greater_than_zero(json!({"c": null, "c_per_m": 0, "length": 3})),
                // case::must_specify_length_when_thermal_mass_per_m_provided(json!({
                //     "thermal_mass_per_m": 5,
                //     "length": null,
                // })), // this won't error but will just ignore thermal_mass_per_m, which is OK
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<WetEmitter>(valid_example, inputs);
            }
        }

        mod ufh {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(WetEmitter::Ufh {
                    equivalent_specific_thermal_mass: 80.,
                    system_performance_factor: 5.,
                    emitter_floor_area: 40.,
                    frac_convective: 0.9,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::equivalent_specific_thermal_mass_greater_than_zero(json!({"equivalent_specific_thermal_mass": 0})
                ),
                case::system_performance_factor_greater_than_zero(json!({"system_performance_factor": 0})
                ),
                case::emitter_floor_area_greater_than_zero(json!({"emitter_floor_area": 0})),
                case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
                case::frac_convective_at_most_one(json!({"frac_convective": 2})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<WetEmitter>(valid_example, inputs);
            }
        }

        mod fancoil {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(WetEmitter::Fancoil {
                    n_units: 1,
                    frac_convective: 0.8,
                    fancoil_test_data: FancoilTestData {
                        fan_speed_data: vec![
                            FanSpeedData {
                                temperature_diff: 80.,
                                power_output: vec![2.7, 3.6, 5., 5.3, 6.2, 7.4],
                            },
                            FanSpeedData {
                                temperature_diff: 70.,
                                power_output: vec![2.3, 3.1, 4.2, 4.5, 5.3, 6.3],
                            },
                            FanSpeedData {
                                temperature_diff: 60.,
                                power_output: vec![1.9, 2.6, 3.5, 3.8, 4.4, 5.3],
                            },
                            FanSpeedData {
                                temperature_diff: 50.,
                                power_output: vec![1.5, 2., 2.8, 3., 3.5, 4.2],
                            },
                        ],
                        fan_power_w: vec![15., 19., 25., 33., 43., 56.],
                    },
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::n_units_greater_than_zero(json!({"n_units": 0})),
                case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
                case::frac_convective_at_most_one(json!({"frac_convective": 2})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<WetEmitter>(valid_example, inputs);
            }
        }
    }

    mod window_shading {
        use super::*;

        mod obstacle {
            use super::*;
            use crate::core::external_conditions::WindowShadingObstacle;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(WindowShading::Obstacle(WindowShadingObstacle {
                    height: 10.,
                    distance: 10.,
                    transparency: 0.6,
                }))
                .unwrap()
            }

            #[rstest(inputs,
                case::height_greater_than_zero(json!({"height": 0})),
                case::distance_at_least_zero(json!({"distance": -1})),
                case::transparency_at_least_zero(json!({"transparency": -1})),
                case::transparency_at_most_one(json!({"transparency": 2})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<WindowShading>(valid_example, inputs);
            }
        }

        mod object {
            use super::*;
            use crate::core::external_conditions::WindowShadingObject;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(WindowShading::SideFinLeft(WindowShadingObject {
                    depth: 10.,
                    distance: 1.5,
                }))
                .unwrap()
            }

            #[rstest(inputs,
                case::depth_greater_than_zero(json!({"depth": 0})),
                case::distance_at_least_zero(json!({"distance": -1})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<WindowShading>(valid_example, inputs);
            }
        }
    }

    mod bath {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(BathDetails {
                size: 10.,
                cold_water_source: "cold water source".into(),
                hot_water_source: None,
                flowrate: 2.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::flowrate_greater_than_zero(json!({"flowrate": 0})),
            case::size_greater_than_zero(json!({"size": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<BathDetails>(valid_example, inputs);
        }
    }

    mod energy_supply {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(EnergySupplyDetails {
                fuel: FuelType::EnergyFromEnvironment,
                diverter: None,
                electric_battery: None,
                factor: None,
                priority: None,
                is_export_capable: true,
                threshold_charges: None,
                threshold_charges_export: None,
                tariff_export: None,
                threshold_prices: None,
                threshold_prices_export: None,
                power_limit_battery_import: None,
                power_limit_export: None,
                tariff: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::threshold_charges_at_least_12_items(json!({"threshold_charges": [0, 1, 1]})),
            case::threshold_charges_at_most_12_items(json!({"threshold_charges": [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]})
            ),
            case::threshold_charges_item_at_most_one(json!({"threshold_charges": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2]})
            ),
            case::threshold_charges_item_at_least_zero(json!({"threshold_charges": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1]})
            ),
            case::threshold_prices_at_least_12_items(json!({"threshold_prices": [0, 1, 1]})),
            case::threshold_prices_at_most_12_items(json!({"threshold_prices": [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]})
            ),
            case::power_limit_export_should_not_be_zero(json!({"power_limit_export": 0})),
            case::power_limit_export_should_not_be_negative(json!({"power_limit_export": -1})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<EnergySupplyDetails>(valid_example, inputs);
        }

        #[fixture]
        fn energy_supply_input(mut baseline_demo_file_json: JsonValue) -> JsonValue {
            let data = baseline_demo_file_json
                .get_mut("EnergySupply")
                .unwrap()
                .get_mut("mains elec")
                .unwrap();
            data["ElectricBattery"] = json!({
                "battery1": {
                    "capacity": 2,
                    "charge_discharge_efficiency_round_trip": 0.9,
                    "battery_age": 5,
                    "minimum_charge_rate_one_way_trip": 0.001,
                    "maximum_charge_rate_one_way_trip": 2,
                    "maximum_discharge_rate_one_way_trip": 2,
                    "battery_location": "inside",
                    "grid_charging_possible": true,
                    "grid_exporting_possible": true,
                },
                "battery2": {
                    "capacity": 10,
                    "charge_discharge_efficiency_round_trip": 0.65,
                    "battery_age": 10,
                    "minimum_charge_rate_one_way_trip": 0.001,
                    "maximum_charge_rate_one_way_trip": 1.0,
                    "maximum_discharge_rate_one_way_trip": 1.0,
                    "battery_location": "outside",
                    "grid_charging_possible": true,
                    "grid_exporting_possible": true,
                },
            });
            data["diverter"] = json!({
                "immersion_diverter": {
                    "HeatSource": "immersion",
                    "Controlmax": "controlmax_diverter",
                },
            });
            data["priority"] = json!(["battery1", "immersion_diverter", "battery2",]);

            data.clone()
        }

        #[rstest]
        fn test_validate_priority(energy_supply_input: JsonValue) {
            let input: EnergySupplyDetails = serde_json::from_value(energy_supply_input).unwrap();
            assert!(input.validate().is_ok());
        }

        #[rstest]
        #[case(&[], "Priority list must be either Null or populated with keys from 'ElectricBattery' and 'diverter' keys."
        )]
        #[case(&["battery1", "immersion_diverter"], "All ElectricBattery keys must all be in priority list."
        )]
        #[case(&["battery1", "battery2"], "All diverter keys must all be in priority list.")]
        #[case(&["battery1", "immersion_diverter", "battery2", "not_a_battery_or_diverter"], "Priority list must only contain keys in either 'ElectricBattery' or 'diverter'."
        )]
        fn test_validate_priority_invalid(
            #[case] priority: &[&str],
            #[case] expected_message: &str,
            mut energy_supply_input: JsonValue,
        ) {
            energy_supply_input["priority"] = json!(priority);
            let input: EnergySupplyDetails = serde_json::from_value(energy_supply_input).unwrap();
            assert!(
                input.validate().is_err(),
                "Energy supply priority test failure: {}",
                expected_message
            );
        }

        #[rstest]
        fn test_power_limit_export_rejected_without_export_capable() {
            let energy_supply: EnergySupplyDetails = serde_json::from_value(json!({
                "fuel": "energy_from_environment",
                "is_export_capable": false,
                "power_limit_export": 5.0,
            }))
            .unwrap();
            assert!(energy_supply.validate().is_err());
        }

        // test_power_limit_export_accepted_when_export_capable is skipped as it doesn't really test anything
    }

    mod heat_source {
        use super::*;

        mod immersion_heater {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterHeatSource::ImmersionHeater {
                    power: 12.,
                    energy_supply: "mains elec".into(),
                    controls: ControlReferences::Bounded {
                        control_min: "control min".into(),
                        control_max: "control max".into(),
                    }
                    .into(),
                    heater_position: 0.7,
                    thermostat_position: None,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::power_greater_than_zero(json!({"power": 0})),
                case::heater_position_at_least_zero(json!({"heater_position": -1})),
                case::heater_position_less_than_one(json!({"heater_position": 2})),
                case::thermostat_position_at_least_zero(json!({"thermostat_position": -1})),
                case::thermostat_position_less_than_one(json!({"thermostat_position": 2})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterHeatSource>(valid_example, inputs);
            }
        }

        mod solar_thermal_system {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterHeatSource::SolarThermalSystem {
                    solar_cell_location: SolarCollectorLoopLocation::Out,
                    area_module: 10.,
                    modules: 1,
                    peak_collector_efficiency: 0.8,
                    incidence_angle_modifier: 0.9,
                    first_order_hlc: 3.5,
                    second_order_hlc: 0.,
                    collector_mass_flow_rate: 1.,
                    power_pump: 100.,
                    power_pump_control: 10.,
                    energy_supply: "mains elec".into(),
                    tilt: 56.,
                    orientation360: 234.0.into(),
                    solar_loop_piping_hlc: 0.5,
                    heater_position: 0.8,
                    control_max: "control max".into(),
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::area_module_greater_than_zero(json!({"area_module": 0})),
                case::collector_mass_flow_rate_greater_than_zero(json!({"collector_mass_flow_rate": 0})
                ),
                case::first_order_hlc_greater_than_zero(json!({"first_order_hlc": 0})),
                case::incidence_angle_modifier_greater_than_zero(json!({"incidence_angle_modifier": 0})
                ),
                case::incidence_angle_modifier_at_most_one(json!({"incidence_angle_modifier": 2})
                ),
                case::peak_collector_efficiency_greater_than_zero(json!({"peak_collector_efficiency": 0})
                ),
                case::peak_collector_efficiency_at_most_one(json!({"peak_collector_efficiency": 2})
                ),
                case::power_pump_at_least_zero(json!({"power_pump": -1})),
                case::power_pump_control_at_least_zero(json!({"power_pump_control": -1})),
                case::second_order_hlc_at_least_zero(json!({"second_order_hlc": -1})),
                case::solar_loop_piping_hlc_greater_than_zero(json!({"solar_loop_piping_hlc": 0})),
                case::modules_greater_than_zero(json!({"modules": 0})),
                case::orientation_at_most_180(json!({"orientation360": -1})),
                case::orientation_at_least_minus_180(json!({"orientation360": 361})),
                case::heater_position_at_least_zero(json!({"heater_position": -1})),
                case::heater_position_less_than_one(json!({"heater_position": 2})),
                case::tilt_at_least_zero(json!({"tilt": -1})),
                case::tilt_at_most_90(json!({"tilt": 91})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterHeatSource>(valid_example, inputs);
            }
        }

        mod wet_service {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterHeatSource::ServiceWaterRegular {
                    name: Default::default(),
                    temp_flow_limit_upper: None,
                    heater_position: 0.5,
                    thermostat_position: None,
                    controls: ControlReferences::Bounded {
                        control_max: "control max".into(),
                        control_min: "control min".into(),
                    }
                    .into(),
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::heater_position_at_least_zero(json!({"heater_position": -1})),
                case::heater_position_less_than_one(json!({"heater_position": 2})),
                case::thermostat_position_at_least_zero(json!({"thermostat_position": -1})),
                case::thermostat_position_less_than_one(json!({"thermostat_position": 2})),
                case::temp_flow_limit_upper_greater_than_zero(json!({"temp_flow_limit_upper": 0})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterHeatSource>(valid_example, inputs);
            }
        }

        mod heat_pump_hot_water_only {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(HotWaterHeatSource::HeatPumpHotWaterOnly {
                    power_max: 10.,
                    vol_hw_daily_average: 10.,
                    tank_volume_declared: 10.,
                    heat_exchanger_surface_area_declared: Some(1.3),
                    tank_is_integral: false,
                    daily_losses_declared: 2.3,
                    in_use_factor_mismatch: 0.4,
                    test_data: HeatPumpHotWaterTestData {
                        l: None,
                        m: HeatPumpHotWaterOnlyTestDatum {
                            cop_dhw: 2.5,
                            hw_tapping_prof_daily_total: 5.845,
                            energy_input_measured: 2.338,
                            power_standby: 0.02,
                            hw_vessel_loss_daily: 2.0,
                        },
                    },
                    energy_supply: "mains elec".into(),
                    controls: ControlReferences::Bounded {
                        control_min: "control min".into(),
                        control_max: "control max".into(),
                    }
                    .into(),
                    heater_position: 0.5,
                    thermostat_position: None,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::heater_position_at_least_zero(json!({"heater_position": -1})),
                case::heater_position_at_most_one(json!({"heater_position": 2})),
                case::thermostat_position_at_least_zero(json!({"thermostat_position": -1})),
                case::thermostat_position_less_than_one(json!({"thermostat_position": 2})),
                case::daily_losses_declared_greater_than_zero(json!({"daily_losses_declared": 0})),
                case::heat_exchanger_surface_area_declared_greater_than_zero(json!({"heat_exchanger_surface_area_declared": 0})
                ),
                case::in_use_factor_mismatch_greater_than_zero(json!({"in_use_factor_mismatch": 0})
                ),
                case::power_max_greater_than_zero(json!({"power_max": 0})),
                case::vol_hw_daily_average_greater_than_zero(json!({"vol_hw_daily_average": 0})),
                case::tank_volume_declared_greater_than_zero(json!({"tank_volume_declared": 0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<HotWaterHeatSource>(valid_example, inputs);
            }
        }
    }

    /// Return input data for a tank HeatSource holding a hot-water-only heat pump.
    fn hw_only_heat_pump_source(
        tank_is_integral: Option<bool>,
        thermostat_position: Option<Option<f64>>, // in the upstream Python, "None" can be passed here, but should *not* be resolved to a default positive value - that's only for when this kwarg is not provided
    ) -> JsonValue {
        let tank_is_integral = tank_is_integral.unwrap_or(false);
        let thermostat_position = thermostat_position.unwrap_or(Some(0.66));

        json!({
            "heat pump": {
                "type": "HeatPump_HWOnly",
                "Controlmax": "control max",
                "Controlmin": "control min",
                "EnergySupply": "mains elec",
                "heater_position": 0.5,
                "thermostat_position": thermostat_position,
                "daily_losses_declared": 2.3,
                "heat_exchanger_surface_area_declared": 1.3,
                "tank_is_integral": tank_is_integral,
                "in_use_factor_mismatch": 0.4,
                "power_max": 10,
                "tank_volume_declared": 10,
                "test_data": {
                    "M": {
                        "cop_dhw": 2.5,
                        "hw_tapping_prof_daily_total": 5.845,
                        "energy_input_measured": 2.338,
                        "power_standby": 0.02,
                        "hw_vessel_loss_daily": 2.0,
                    }
                },
                "vol_hw_daily_average": 10,
            }
        })
    }

    /// Return input data for tank HeatSource entries holding immersion heaters.
    fn immersion_heater_sources(positions: &[(&str, f64, f64)]) -> JsonValue {
        JsonValue::Object(
            positions
                .iter()
                .map(|(name, heater_position, thermostat_position)| {
                    (
                        name.to_string(),
                        json!({
                            "type": "ImmersionHeater",
                            "Controlmax": "control max",
                            "Controlmin": "control min",
                            "EnergySupply": "mains elec",
                            "heater_position": heater_position,
                            "thermostat_position": thermostat_position,
                            "power": 12,
                        }),
                    )
                })
                .collect(),
        )
    }

    /// Return input data for a tank HeatSource holding a solar thermal system.
    fn solar_thermal_source(
        heater_position: Option<f64>,
        thermostat_position: Option<f64>,
    ) -> JsonValue {
        let heater_position = heater_position.unwrap_or(0.08);

        let mut source = json!({
            "type": "SolarThermalSystem",
            "Controlmax": "control max",
            "EnergySupply": "mains elec",
            "area_module": 10,
            "collector_mass_flow_rate": 1,
            "first_order_hlc": 3.5,
            "heater_position": heater_position,
            "incidence_angle_modifier": 0.9,
            "modules": 1,
            "orientation360": 234,
            "peak_collector_efficiency": 0.8,
            "power_pump": 100,
            "power_pump_control": 10,
            "second_order_hlc": 0,
            "solar_loop_piping_hlc": 0.5,
            "sol_loc": "OUT",
            "tilt": 56,
        });
        if let Some(thermostat_position) = thermostat_position {
            source["thermostat_position"] = json!(thermostat_position);
        }

        json!({"solar": source})
    }

    mod smart_hot_water_tank {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(HotWaterSourceDetails::SmartHotWaterTank {
                details: SmartHotWaterTankDetails {
                    volume: 10.,
                    power_pump_kw: 5.,
                    max_flow_rate_pump_l_per_min: 10.,
                    temp_usable: 40.,
                    temp_setpnt_max: "test".into(),
                    daily_losses: 2.3,
                    heat_exchanger_surface_area: None,
                    init_temp: 15.,
                    cold_water_source: "cold water source".into(),
                    energy_supply_pump: "mains elec".into(),
                    heat_source: IndexMap::default(),
                    primary_pipework: None,
                },
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::daily_losses_greater_than_zero(json!({"daily_losses": 0})),
            case::max_flow_rate_pump_l_per_min_greater_than_zero(json!({"max_flow_rate_pump_l_per_min": 0})
            ),
            case::power_pump_kw_greater_than_zero(json!({"power_pump_kW": 0})),
            case::volume_greater_than_zero(json!({"volume": 0})),
            case::init_temp_at_least_zero(json!({"init_temp": -2})),
            case::temp_usable_at_least_zero(json!({"temp_usable": -2})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<HotWaterSourceDetails>(valid_example, inputs);
        }

        #[rstest]
        /// An integral tank must not declare a heat-exchanger surface area.
        fn test_integral_tank_forbids_heat_exchanger_area(valid_example: JsonValue) {
            let mut tank = valid_example;
            tank["HeatSource"] = hw_only_heat_pump_source(true.into(), Some(None));
            tank["heat_exchanger_surface_area"] = json!(1.2);

            let hot_water_source: HotWaterSourceDetails = serde_json::from_value(tank).unwrap();
            assert!(hot_water_source.validate().is_err());
        }

        #[rstest]
        /// An integral tank with a HeatPump_HWOnly source may omit the exchanger area.
        fn test_integral_tank_allows_omitted_heat_exchanger_area(valid_example: JsonValue) {
            let mut tank = valid_example;
            tank["HeatSource"] = hw_only_heat_pump_source(true.into(), Some(None));

            let hot_water_source: HotWaterSourceDetails = serde_json::from_value(tank).unwrap();
            assert!(hot_water_source.validate().is_ok());
        }

        #[rstest]
        /// A separate tank with a HeatPump_HWOnly source must declare the exchanger area.
        fn test_separate_tank_requires_heat_exchanger_area(valid_example: JsonValue) {
            let mut tank = valid_example;
            tank["HeatSource"] = hw_only_heat_pump_source(None, Some(None));

            let hot_water_source: HotWaterSourceDetails = serde_json::from_value(tank).unwrap();
            assert!(hot_water_source.validate().is_err());
        }

        #[rstest]
        /// A separate tank with a HeatPump_HWOnly source must declare the exchanger area.
        fn test_separate_tank_accepts_heat_exchanger_area(valid_example: JsonValue) {
            let mut tank = valid_example;
            tank["HeatSource"] = hw_only_heat_pump_source(None, Some(None));
            tank["heat_exchanger_surface_area"] = json!(1.2);

            let hot_water_source: HotWaterSourceDetails = serde_json::from_value(tank).unwrap();
            assert!(hot_water_source.validate().is_ok());
        }

        #[rstest]
        /// A heat source of a smart tank that declares a thermostat position is rejected.
        fn test_declared_thermostat_position_rejected(valid_example: JsonValue) {
            let mut tank = valid_example;
            tank["HeatSource"] = hw_only_heat_pump_source(Some(true), Some(Some(0.66)));

            let hot_water_source: HotWaterSourceDetails = serde_json::from_value(tank).unwrap();

            assert!(hot_water_source.validate().is_err());
        }
    }

    mod mechanical_ventilation {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(MechanicalVentilation {
                supply_air_flow_rate_control: SupplyAirFlowRateControlType::Oda,
                supply_air_temperature_control_type: SupplyAirTemperatureControlType::NoControl,
                mvhr_efficiency: None,
                mvhr_location: None,
                control: None,
                sfp: 1.2,
                sfp_in_use_factor: 0.0,
                energy_supply: "mains elec".into(),
                design_outdoor_air_flow_rate: 10.,
                ductwork: vec![],
                vent_data: MechVentData::Mvhr {
                    position_intake: MechanicalVentilationPosition {
                        orientation360: 180.0.into(),
                        pitch: 90.,
                        mid_height_air_flow_path: 3.0,
                    },
                    position_exhaust: MechanicalVentilationPosition {
                        orientation360: 0.0.into(),
                        pitch: 90.,
                        mid_height_air_flow_path: 2.0,
                    },
                },
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::sfp_greater_than_zero(json!({"sfp": -1})),
            case::design_outdoor_air_flow_rate_greater_than_zero(json!({"design_outdoor_air_flow_rate": -1})
            ),
            case::mvhr_eff_at_least_zero(json!({"mvhr_eff": -1})),
            case::mech_vent_mvhr_needs_both_position_intake_and_position_exhaust(json!({"vent_type": "MVHR", "position_intake": null})
            ),
            case::mech_vent_mvhr_needs_both_position_intake_and_position_exhaust(json!({"vent_type": "MVHR", "position_exhaust": null})
            ),
            case::mech_vent_mvhr_uses_position_intake_and_position_exhaust_not_legacy_fields(json!({"orientation360": 234})
            ),
            case::mech_vent_mvhr_uses_position_intake_and_position_exhaust_not_legacy_fields(json!({"pitch": 12})
            ),
            case::mech_vent_mvhr_uses_position_intake_and_position_exhaust_not_legacy_fields(json!({"mid_height_air_flow_path": 4})
            ),
            case::mech_vent_piv_uses_position_exhaust_xor_legacy_fields(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": {
                        "orientation360": 0,
                        "pitch": 90,
                        "mid_height_air_flow_path": 2.0,
                    },
                    "orientation360": 345,
                })),
            case::mech_vent_piv_uses_position_exhaust_xor_legacy_fields(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": {
                        "orientation360": 0,
                        "pitch": 90,
                        "mid_height_air_flow_path": 2.0,
                    },
                    "pitch": 34,
                })),
            case::mech_vent_piv_uses_position_exhaust_xor_legacy_fields(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": {
                        "orientation360": 0,
                        "pitch": 90,
                        "mid_height_air_flow_path": 2.0,
                    },
                    "mid_height_air_flow_path": 3,
                })),
            case::mech_vent_piv_uses_position_exhaust_or_legacy_fields(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": null,
                    "orientation360": null,
                    "pitch": null,
                    "mid_height_air_flow_path": 3,
                })),
            case::mech_vent_piv_uses_position_exhaust_or_legacy_fields(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": null,
                    "orientation360": 234,
                    "pitch": null,
                    "mid_height_air_flow_path": null,
                })),
            case::mech_vent_piv_uses_position_exhaust_or_legacy_fields(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": null,
                    "orientation360": null,
                    "pitch": 23,
                    "mid_height_air_flow_path": null,
                })),
            case::mech_vent_piv_does_not_have_position_intake(json!({
                    "vent_type": "Positive input ventilation",
                    "position_exhaust": {
                        "orientation360": 0,
                        "pitch": 90,
                        "mid_height_air_flow_path": 2.0,
                    },
                    "position_intake": {
                        "orientation360": 180,
                        "pitch": 90,
                        "mid_height_air_flow_path": 3.0,
                    },
                })),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<MechanicalVentilation>(valid_example, inputs);
        }

        #[rstest]
        /// Test that leakage while stopped can be given for an intermittent extract fan
        fn test_leakage_when_stopped_accepted_for_intermittent_fan(mut valid_example: JsonValue) {
            valid_example["vent_type"] = json!(MechVentType::IntermittentMev);
            valid_example["position_intake"] = json!(null);
            valid_example["position_exhaust"] = json!({
                "orientation360": 0,
                "pitch": 90,
                "mid_height_air_flow_path": 2.0,
            });
            valid_example["leakage_when_stopped"] = json!({
                "back_draught_protection": json!(BackDraughtProtection::InternalDamper),
                "diameter": json!(ExtractFanDiameter::Diameter100mm),
            });

            let mech_vent: MechanicalVentilation = serde_json::from_value(valid_example).unwrap();

            if let MechanicalVentilation {
                vent_data:
                    MechVentData::IntermittentMev {
                        leakage_when_stopped,
                        ..
                    },
                ..
            } = mech_vent
            {
                assert_eq!(
                    leakage_when_stopped.back_draught_protection,
                    BackDraughtProtection::InternalDamper
                );
                assert_eq!(
                    leakage_when_stopped.diameter,
                    ExtractFanDiameter::Diameter100mm
                );
            } else {
                panic!("Expected MechanicalVentilation to have leakage_when_stopped");
            }
        }

        #[rstest]
        /// Test that an intermittent extract fan must state the leakage while stopped
        fn test_leakage_when_stopped_required_for_intermittent_fan(mut valid_example: JsonValue) {
            valid_example["vent_type"] = json!(MechVentType::IntermittentMev);
            valid_example["position_intake"] = json!(null);
            valid_example["position_exhaust"] = json!({
                "orientation360": 0,
                "pitch": 90,
                "mid_height_air_flow_path": 2.0,
            });
            valid_example["leakage_when_stopped"] = json!(null);

            assert!(
                serde_json::from_value::<MechanicalVentilation>(valid_example.clone()).is_err()
            );
        }

        #[rstest]
        /// Test that leakage while stopped is rejected for a fan that never stops
        fn test_leakage_when_stopped_rejected_for_continuously_running_fan(
            mut valid_example: JsonValue,
        ) {
            valid_example["leakage_when_stopped"] = json!({
                "back_draught_protection": json!(BackDraughtProtection::InternalDamper),
                "diameter": json!(ExtractFanDiameter::Diameter100mm),
            });

            let mech_vent =
                serde_json::from_value::<MechanicalVentilation>(valid_example.clone()).unwrap();

            assert!(mech_vent.validate().is_err());
        }

        #[rstest]
        /// Test that a fan size with no measured leakage data is rejected
        ///
        /// Fans without back-draught protection are only made in the smaller size.
        fn test_leakage_when_stopped_rejects_unmeasured_combination() {
            assert!(MechanicalVentilationLeakageWhenStopped {
                back_draught_protection: BackDraughtProtection::None,
                diameter: ExtractFanDiameter::Diameter150mm,
            }
            .validate()
            .is_err());
        }
    }

    mod photovoltaic_system {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(PhotovoltaicSystem {
                _type: Default::default(),
                peak_power: 10.,
                ventilation_strategy: PhotovoltaicVentilationStrategy::Unventilated,
                pitch: 90.,
                orientation360: 30.0.into(),
                base_height: 10.,
                height: 10.,
                width: 10.,
                energy_supply: "mains elec".into(),
                shading: vec![],
                inverter_peak_power_ac: 1.4,
                inverter_peak_power_dc: 3.5,
                inverter_is_inside: true,
                inverter_type: InverterType::StringInverter,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::base_height_at_least_zero(json!({"base_height": -1})),
            case::height_greater_than_zero(json!({"height": 0})),
            case::inverter_peak_power_ac_greater_than_zero(json!({"inverter_peak_power_ac": 0})),
            case::inverter_peak_power_dc_greater_than_zero(json!({"inverter_peak_power_dc": 0})),
            case::peak_power_greater_than_zero(json!({"peak_power": 0})),
            case::width_greater_than_zero(json!({"width": 0})),
            case::orientation_at_most_180(json!({"orientation360": -1})),
            case::orientation_at_least_minus_180(json!({"orientation360": 361})),
            case::pitch_at_least_zero(json!({"pitch": -1})),
            case::pitch_at_most_90(json!({"pitch": 91})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<PhotovoltaicSystem>(valid_example, inputs);
        }
    }

    mod photovoltaic_system_with_panels {
        use super::*;
        use monostate::MustBeStr;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(PhotovoltaicSystemWithPanels {
                _type: MustBeStr::default(),
                energy_supply: "mains elec".into(),
                inverter_peak_power_ac: 1.4,
                inverter_peak_power_dc: 3.5,
                inverter_is_inside: true,
                panels: vec![PhotovoltaicPanel {
                    peak_power: 2.5,
                    ventilation_strategy: PhotovoltaicVentilationStrategy::ModeratelyVentilated,
                    pitch: 30.,
                    orientation360: 180.0.into(),
                    base_height: 10.,
                    height: 1.,
                    width: 1.,
                    shading: vec![],
                }],
                inverter_type: InverterType::StringInverter,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::inverter_peak_power_ac_greater_than_zero(json!({"inverter_peak_power_ac": 0})),
            case::inverter_peak_power_dc_greater_than_zero(json!({"inverter_peak_power_dc": 0})),
            case::panels_at_least_one_item(json!({"panels": []})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<PhotovoltaicSystemWithPanels>(valid_example, inputs);
        }
    }

    mod photovoltaic_panel {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(PhotovoltaicPanel {
                peak_power: 1.3,
                ventilation_strategy: PhotovoltaicVentilationStrategy::Unventilated,
                pitch: 34.,
                orientation360: Orientation360::from(245.),
                base_height: 1.2,
                height: 2.3,
                width: 4.3,
                shading: vec![],
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::peak_power_greater_than_zero(json!({"peak_power": 0})),
            case::base_height_at_least_zero(json!({"base_height": -1})),
            case::width_greater_than_zero(json!({"width": 0})),
            case::orientation_at_most_180(json!({"orientation360": -1})),
            case::orientation_at_least_minus_180(json!({"orientation360": 361})),
            case::pitch_at_least_zero(json!({"pitch": -1})),
            case::pitch_at_most_90(json!({"pitch": 91})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<PhotovoltaicPanel>(valid_example, inputs);
        }
    }

    mod shading_object {
        use super::*;
        use crate::core::external_conditions::{ShadingObject, ShadingObjectType};

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ShadingObject {
                object_type: ShadingObjectType::Obstacle,
                height: 10.,
                distance: 10.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::distance_greater_than_zero(json!({"distance": 0})),
            case::height_greater_than_zero(json!({"height": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ShadingObject>(valid_example, inputs);
        }
    }

    mod shading_segment {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ShadingSegment {
                start360: 0.0.into(),
                end360: 360.0.into(),
                shading_objects: vec![],
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::end_at_most_180(json!({"end360": -1})),
            case::end_at_least_minus_180(json!({"end360": 361})),
            case::start_at_most_180(json!({"start360": -1})),
            case::start_at_least_minus_180(json!({"start360": 361})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ShadingSegment>(valid_example, inputs);
        }
    }

    mod air_conditioning {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(SpaceCoolSystemDetails::AirConditioning {
                cooling_capacity: 1.2,
                efficiency: 4.3,
                frac_convective: 0.2,
                energy_supply: "mains elec".into(),
                control: "control".into(),
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
            case::frac_convective_at_most_one(json!({"frac_convective": 2})),
            case::efficiency_greater_than_zero(json!({"efficiency": 0})),
            case::cooling_capacity_greater_than_zero(json!({"cooling_capacity": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<SpaceCoolSystemDetails>(valid_example, inputs);
        }
    }

    mod space_heat_system {
        use super::*;

        mod instant_electric_heater {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(SpaceHeatSystemDetails::InstantElectricHeater {
                    rated_power: 6.0,
                    constant: None,
                    constant_per_kw: None,
                    exponent: None,
                    thermal_mass: None,
                    frac_convective: 0.3,
                    energy_supply: "mains elec".into(),
                    control: "control".into(),
                    thermal_mass_per_kw: None,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
                case::frac_convective_at_most_one(json!({"frac_convective": 2})),
                case::rated_power_greater_than_zero(json!({"rated_power": 0})),
                case::constant_needed_when_thermal_mass_given(json!({"thermal_mass": 100})),
                case::constant_needed_when_thermal_mass_per_kw_given(json!({"thermal_mass_per_kw": 100})
                ),
                case::exponent_needed_when_thermal_mass_per_kw_given(json!({"thermal_mass_per_kw": 100, "c": 1.2})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }
        }

        mod dry_electric_underfloor_heater {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(SpaceHeatSystemDetails::DryElectricUnderfloorHeater {
                    energy_supply: "mains elec".into(),
                    control: "control".into(),
                    frac_convective: 0.3,
                    rated_power: 6.0,
                    emitter_floor_area: 60.,
                    exponent: 1.,
                    constant_fields: UnderfloorHeaterConstantFields::Absolute { constant: 1. },
                    thermal_mass_fields: UnderfloorHeaterThermalMassFields::Absolute {
                        thermal_mass: 1.,
                    },
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::frac_convective_should_be_at_least_zero(json!({"frac_convective": -1.})),
                case::frac_convective_should_be_at_most_one(json!({"frac_convective": 2.})),
                case::rated_power_should_be_at_least_zero(json!({"rated_power": -1.})),
                case::thermal_mass_or_thermal_mass_per_m2_should_be_given(json!({"thermal_mass": null})
                ),
                case::constant_or_constant_per_m2_should_be_given(json!({"c": null})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }
        }

        mod wet_distribution {
            use super::*;
            use monostate::MustBeBool;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(SpaceHeatSystemDetails::WetDistribution {
                    heat_source: SpaceHeatSystemHeatSource {
                        name: "immersion_system_heating".into(),
                        temp_flow_limit_upper: None,
                    },
                    bypass_fraction_recirculated: Some(0.0),
                    design_flow_temp: 55.0,
                    emitters: vec![WetEmitter::Radiator {
                        exponent: 1.2,
                        frac_convective: 0.4,
                        length_based_fields: LengthBasedRadiatorFields::NoLength {
                            constant: 0.08,
                            thermal_mass: None,
                        },
                    }],
                    pipework: vec![],
                    ecodesign_controller: EcoDesignController {
                        ecodesign_control_class: EcoDesignControllerClass::ClassVI,
                        min_outdoor_temp: None,
                        max_outdoor_temp: None,
                        min_flow_temp: None,
                    },
                    temp_diff_emit_dsgn: 10.0,
                    energy_supply: None,
                    zone: "zone_test".into(),
                    control: "control_test".into(),
                    thermal_mass: None,
                    flow_data: FlowData::Variable {
                        _variable_flow: MustBeBool,
                        max_flow_rate: 18.,
                        min_flow_rate: 3.,
                    },
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::min_and_max_flow_rate_needed_if_variable_flow_true(json!({"variable_flow": true, "min_flow_rate": null, "max_flow_rate": null})
                ),
                case::min_and_max_flow_rate_needed_if_variable_flow_true(json!({"variable_flow": true, "min_flow_rate": 4, "max_flow_rate": null})
                ),
                case::min_and_max_flow_rate_needed_if_variable_flow_true(json!({"variable_flow": true, "min_flow_rate": null, "max_flow_rate": 4})
                ),
                case::design_flow_rate_needed_if_variable_flow_false(json!({"variable_flow": false, "design_flow_rate": null})
                ),
                case::bypass_fraction_recirculated_less_than_one(json!({"bypass_fraction_recirculated": 1})
                ),
                case::bypass_fraction_recirculated_at_least_zero(json!({"bypass_fraction_recirculated": -1})
                ),
                case::design_flow_rate_greater_than_zero(json!({"variable_flow": false, "design_flow_rate": 0})
                ),
                case::max_flow_rate_greater_than_zero(json!({"max_flow_rate": 0})),
                case::min_flow_rate_greater_than_zero(json!({"min_flow_rate": 0})),
                case::temp_diff_emit_dsgn_greater_than_zero(json!({"temp_diff_emit_dsgn": 0})),
                case::thermal_mass_greater_than_zero(json!({"thermal_mass": 0})),
                case::design_flow_temp_greater_than_zero(json!({"design_flow_temp": 0})),
                case::emitters_at_least_one_item(json!({"emitters": []})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }

            fn pipework(location: &str) -> JsonValue {
                json!({
                    "location": location,
                    "internal_diameter_mm": 14,
                    "external_diameter_mm": 16,
                    "length": 10.0,
                    "insulation_thermal_conductivity": 1.0,
                    "insulation_thickness_mm": 0,
                    "surface_reflectivity": false,
                    "pipe_contents": "water",
                })
            }

            fn fancoil_emitter() -> JsonValue {
                json!({
                    "wet_emitter_type": "fancoil",
                    "n_units": 1,
                    "frac_convective": 1.0,
                    "fancoil_test_data": {
                        "fan_power_W": [15, 25],
                        "fan_speed_data": [
                            {"temperature_diff": 50.0, "power_output": [1.5, 2.8]},
                            {"temperature_diff": 60.0, "power_output": [1.9, 3.5]},
                        ],
                    },
                })
            }

            #[rstest]
            /// `thermal_mass` cannot be set when emitters are fancoils.
            fn test_thermal_mass_rejected_for_fancoil(valid_example: JsonValue) {
                let inputs = json!({
                    "emitters": [fancoil_emitter()],
                    "thermal_mass": 0.14,
                });
                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }

            #[rstest]
            /// A fancoil system with no thermal_mass is valid.
            fn test_thermal_mass_absent_for_fancoil_accepted(valid_example: JsonValue) {
                let mut under_test = valid_example;
                under_test["emitters"] = json!([fancoil_emitter()]);
                under_test["thermal_mass"] = json!(null);

                let space_heat_system = serde_json::from_value(under_test).unwrap();

                assert!(matches!(
                    space_heat_system,
                    SpaceHeatSystemDetails::WetDistribution {
                        thermal_mass: None,
                        ..
                    }
                ));
            }

            #[rstest]
            /// Internal space heating pipework is permitted.
            fn test_internal_pipework_accepted(valid_example: JsonValue) {
                let mut under_test = valid_example;
                under_test["pipework"] = json!([pipework("internal")]);

                let space_heat_system = serde_json::from_value(under_test).unwrap();

                if let SpaceHeatSystemDetails::WetDistribution { pipework, .. } = space_heat_system
                {
                    assert!(!pipework.is_empty());
                    assert!(matches!(
                        pipework[0].location,
                        WaterPipeworkLocation::Internal
                    ));
                } else {
                    panic!(
                        "Unexpected space heat system details: {:?}",
                        space_heat_system
                    );
                }
            }

            #[rstest]
            /// External space heating pipework is rejected, as it has no calculation effect.
            fn test_external_pipework_rejected(valid_example: JsonValue) {
                let inputs = json!({"pipework": [pipework("external")]});

                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }
        }

        mod warm_air {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(SpaceHeatSystemDetails::WarmAir {
                    frac_convective: 0.8,
                    heat_source: SpaceHeatSystemHeatSource {
                        name: "immersion_system_heating".into(),
                        temp_flow_limit_upper: None,
                    },
                    control: "control".into(),
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
                case::frac_convective_at_most_one(json!({"frac_convective": 2})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }
        }

        mod electric_storage_heater {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(SpaceHeatSystemDetails::ElectricStorageHeater {
                    control_charger: "control_charger_test".into(),
                    dry_core_max_output: vec![[0.0, 0.0], [0.5, 1.5], [1.0, 3.0]],
                    dry_core_min_output: vec![[0.0, 0.0], [0.5, 0.02], [1.0, 0.05]],
                    energy_supply: "energy_supply_test".into(),
                    frac_convective: 0.2,
                    n_units: 1,
                    pwr_in: 3.7,
                    state_of_charge_init: 0.,
                    rated_power_instant: 2.5,
                    storage_capacity: 20.,
                    control: "control_test".into(),
                    air_flow_type: ElectricStorageHeaterAirFlowType::FanAssisted,
                    fan_pwr: 11.0,
                    zone: "zone_test".into(),
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::first_soc_value_in_dry_core_max_output_must_be_zero(json!({"dry_core_max_output": [[0.1, 0.0], [0.5, 1.5], [1.0, 3.0]]})
                ),
                case::last_soc_value_in_dry_core_max_output_must_be_one(json!({"dry_core_max_output": [[0.0, 0.0], [0.5, 1.5], [0.9, 3.0]]})
                ),
                case::dry_core_max_output_values_must_be_increasing(json!({"dry_core_max_output": [[0.0, 0.0], [0.7, 1.5], [0.5, 3.0], [1.0, 3.5]]})
                ),
                case::first_soc_value_in_dry_core_min_output_must_be_zero(json!({"dry_core_min_output": [[0.1, 0.0], [0.5, 0.02], [1.0, 0.05]]})
                ),
                case::last_soc_value_in_dry_core_min_output_must_be_one(json!({"dry_core_min_output": [[0.0, 0.0], [0.5, 0.02], [0.9, 0.05]]})
                ),
                case::dry_core_min_output_values_must_be_increasing(json!({"dry_core_min_output": [[0.0, 0.0], [0.7, 0.02], [0.5, 0.03], [1.0, 0.05]]})
                ),
                case::dry_core_max_output_must_have_at_least_two_items(json!({"dry_core_max_output": [[]]})
                ),
                case::dry_core_max_output_item_at_least_zero(json!({"dry_core_max_output": [[-1], [-1]]})
                ),
                case::dry_core_min_output_must_have_at_least_two_items(json!({"dry_core_min_output": [[]]})
                ),
                case::dry_core_min_output_item_at_least_zero(json!({"dry_core_min_output": [[-1], [-1]]})
                ),
                case::fan_pwr_at_least_zero(json!({"fan_pwr": -1})),
                case::pwr_in_greate_than_zero(json!({"pwr_in": 0})),
                case::rated_power_instant_at_least_zero(json!({"rated_power_instant": -1})),
                case::frac_convective_at_least_zero(json!({"frac_convective": -1})),
                case::frac_convective_at_most_one(json!({"frac_convective": 2})),
                case::n_units_greater_than_zer(json!({"n_units": 0})),
                case::storage_capacity_greater_than_zero(json!({"storage_capacity": 0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<SpaceHeatSystemDetails>(valid_example, inputs);
            }

            #[rstest]
            fn test_validate_dry_core_output_when_no_input(valid_example: JsonValue) {
                let modified_input = merge_json_onto_base(
                    valid_example.clone(),
                    &json!({"dry_core_max_output": []}),
                );
                let space_heat_system: SpaceHeatSystemDetails =
                    serde_json::from_value(modified_input).unwrap();
                if let SpaceHeatSystemDetails::ElectricStorageHeater {
                    dry_core_max_output,
                    ..
                } = space_heat_system
                {
                    assert!(dry_core_max_output.is_empty());
                } else {
                    panic!("ElectricStorageHeater variant expected");
                }

                let modified_input =
                    merge_json_onto_base(valid_example, &json!({"dry_core_min_output": []}));
                let space_heat_system: SpaceHeatSystemDetails =
                    serde_json::from_value(modified_input).unwrap();
                if let SpaceHeatSystemDetails::ElectricStorageHeater {
                    dry_core_min_output,
                    ..
                } = space_heat_system
                {
                    assert!(dry_core_min_output.is_empty());
                } else {
                    panic!("ElectricStorageHeater variant expected");
                }
            }
        }
    }

    mod control {
        use super::*;

        mod charge_target {
            use super::*;
            use crate::core::schedule::input::Schedule;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(ControlDetails::ChargeTarget {
                    charge_level: None,
                    external_sensor: None,
                    logic_type: None,
                    charge_target_schedule_or_control:
                        ChargeTargetScheduleOrControlReference::Schedule(Schedule {
                            main: vec![],
                            references: IndexMap::default(),
                        }),
                    temp_charge_cut: None,
                    temp_charge_cut_delta: None,
                    charge_calc_time: default_charge_calc_time(),
                    start_day: 0,
                    time_series_step: 0.1,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::logic_type_automatic_requires_temp_charge_cut(json!({"logic_type": "automatic"})
                ),
                case::logic_type_celect_requires_temp_charge_cut(json!({"logic_type": "celect"})),
                case::logic_type_hhrsh_requires_temp_charge_cut(json!({"logic_type": "hhrsh"})),
                case::temp_charge_cut_at_least_absolute_zero(json!({"temp_charge_cut": -274})),
                case::charge_calc_time_at_least_zero(json!({"charge_calc_time": -1})),
                case::charge_calc_time_less_than_24(json!({"charge_calc_time": 24})),
                case::charge_time_control_or_schedule_should_be_set(json!({"schedule": null})),
                // case::only_one_of_charge_time_control_or_schedule_should_be_set(json!({"charge_time_control": "control"})), // we aren't enforcing this but taking the non-deprecated variant as canonical in this case, and ignoring the schedule field
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<ControlDetails>(valid_example, inputs);
            }
        }

        mod setpoint_timer {
            use super::*;

            #[fixture]
            fn base_data() -> JsonValue {
                json!({
                    "type": "SetpointTimeControl",
                    "start_day": 0,
                    "time_series_step": 1.0,
                    "schedule": {"main": [{"value": 21.0, "repeat": 24}]},
                })
            }

            /// Test that valid setpoint bounds pass validation.
            #[rstest]
            fn test_valid_setpoint_bounds(base_data: JsonValue) {
                let data = merge_json_onto_base(
                    base_data,
                    &json!({"setpoint_min": 18.0, "setpoint_max": 25.0, "default_to_max": false}),
                );

                let control: ControlDetails = serde_json::from_value(data).unwrap();
                assert!(matches!(control, ControlDetails::SetpointTimer { .. }));
                if let ControlDetails::SetpointTimer {
                    setpoint_bounds:
                        Some(
                            SetpointBoundsInput::MinAndMax {
                                setpoint_min,
                                setpoint_max,
                                ..
                            },
                            ..,
                        ),
                    ..
                } = control
                {
                    assert_eq!(setpoint_min, 18.0);
                    assert_eq!(setpoint_max, 25.0);
                } else {
                    panic!("control was expected to be a setpoint timer type");
                }
            }

            #[rstest]
            fn test_invalid_setpoint_bounds(base_data: JsonValue) {
                let data = merge_json_onto_base(
                    base_data,
                    &json!({
                        "setpoint_min": 18.0,
                        "setpoint_max": 18.0,  // Equal to min - should fail
                        "default_to_max": false, // need to specify default_to_max when min and max present
                    }),
                );

                let control: Result<ControlDetails, _> = serde_json::from_value(data);

                assert!(match control {
                    Ok(control) => control.validate().is_err(),
                    Err(_) => true,
                });
            }

            #[rstest(inputs,
                case::advanced_start_at_least_zero(json!({"advanced_start": -1})),
            )]
            fn test_validate_range_constraints(base_data: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<ControlDetails>(base_data, inputs);
            }
        }

        mod on_off_cost_minimising {
            use super::*;
            use crate::core::schedule::input::Schedule;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(ControlDetails::OnOffCostMinimising {
                    schedule: Schedule {
                        main: vec![],
                        references: IndexMap::default(),
                    },
                    start_day: 0,
                    time_series_step: 1.,
                    time_on_daily: 1.,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::time_on_daily_greater_than_zero(json!({"time_on_daily": 0})),
                case::time_on_daily_at_most_24(json!({"time_on_daily": 25})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<ControlDetails>(valid_example, inputs);
            }
        }
    }

    mod waste_water_heat_recovery_system {
        use super::*;
        use monostate::MustBeStr;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(WasteWaterHeatRecoveryDetails {
                _type: MustBeStr::default(),
                cold_water_source: "header tank".into(),
                flow_rates: vec![],
                system_a_efficiencies: Some(vec![]),
                system_a_utilisation_factor: Some(1.),
                system_b_efficiencies: None,
                system_b_utilisation_factor: None,
                system_c_efficiencies: None,
                system_c_utilisation_factor: None,
                system_b_efficiency_factor: default_system_b_efficiency_factor(),
                system_c_efficiency_factor: default_system_c_efficiency_factor(),
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::flow_rates_and_system_a_efficiencies_must_have_same_length(json!({
                    "system_a_efficiencies": [1, 2, 3],
                    "system_b_efficiencies": [1, 2, 3, 4],
                    "system_c_efficiencies": [1, 2, 3, 4],
                    "flow_rates": [1, 2, 3, 4],
                })),
            case::flow_rates_and_system_b_efficiencies_must_have_same_length(json!({
                    "system_a_efficiencies": [1, 2, 3, 4],
                    "system_b_efficiencies": [1, 2, 3],
                    "system_c_efficiencies": [1, 2, 3, 4],
                    "flow_rates": [1, 2, 3, 4],
                })),
            case::flow_rates_and_system_c_efficiencies_must_have_same_length(json!({
                    "system_a_efficiencies": [1, 2, 3, 4],
                    "system_b_efficiencies": [1, 2, 3, 4],
                    "system_c_efficiencies": [1, 2, 3],
                    "flow_rates": [1, 2, 3, 4],
                })),
            case::system_a_efficiencies_item_greater_than_zero(json!({"system_a_efficiencies": [0]})
            ),
            case::system_a_efficiencies_item_at_most_a_hundred(json!({"system_a_efficiencies": [101]})
            ),
            case::flow_rates_item_greater_than_zero(json!({"flow_rates": [0]})),
            case::system_a_utilisation_factor_greater_than_zero(json!({"system_a_utilisation_factor": 0})
            ),
            case::system_a_utilisation_factor_at_most_one(json!({"system_a_utilisation_factor": 2})
            ),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<WasteWaterHeatRecoveryDetails>(valid_example, inputs);
        }

        /// Test that system B and C fields are truly optional.
        #[rstest]
        fn test_wwhrs_system_b_and_c_fields_optional() {
            let cold_water_source = "test_cold_water_source".into();

            let wwhrs = WasteWaterHeatRecoveryDetails {
                _type: MustBeStr::default(),
                cold_water_source,
                flow_rates: vec![5., 7., 9., 11., 13.],
                system_a_efficiencies: Some(vec![50., 55., 60., 65., 70.]),
                system_a_utilisation_factor: Some(0.9),
                system_b_efficiencies: None,
                system_b_utilisation_factor: None,
                system_c_efficiencies: None,
                system_c_utilisation_factor: None,
                system_b_efficiency_factor: default_system_b_efficiency_factor(),
                system_c_efficiency_factor: default_system_c_efficiency_factor(),
            };

            assert!(wwhrs.system_b_efficiencies.is_none());
            assert!(wwhrs.system_c_efficiencies.is_none());
            assert!(wwhrs.system_b_utilisation_factor.is_none());
            assert!(wwhrs.system_c_utilisation_factor.is_none());
        }

        /// Test WWHRS with all three systems configured.
        #[rstest]
        fn test_wwhrs_with_all_systems() {
            let cold_water_source = "test_cold_water_source".into();

            let wwhrs = WasteWaterHeatRecoveryDetails {
                _type: MustBeStr::default(),
                cold_water_source,
                flow_rates: vec![5., 7., 9., 11., 13.],
                system_a_efficiencies: Some(vec![50., 55., 60., 65., 70.]),
                system_a_utilisation_factor: Some(0.9),
                system_b_efficiencies: Some(vec![40., 44., 48., 52., 56.]),
                system_b_utilisation_factor: Some(0.85),
                system_c_efficiencies: Some(vec![45., 49., 53., 57., 61.]),
                system_c_utilisation_factor: Some(0.88),
                system_b_efficiency_factor: 0.81,
                system_c_efficiency_factor: 0.88,
            };

            // Test that all values are stored correctly
            assert_eq!(
                wwhrs.system_b_efficiencies,
                Some(vec![40., 44., 48., 52., 56.])
            );
            assert_eq!(
                wwhrs.system_c_efficiencies,
                Some(vec![45., 49., 53., 57., 61.])
            );
            assert_eq!(wwhrs.system_b_utilisation_factor, Some(0.85));
            assert_eq!(wwhrs.system_c_utilisation_factor, Some(0.88));
        }

        #[test]
        fn test_no_efficiencies_raises_error() {
            let wwhrs = WasteWaterHeatRecoveryDetails {
                _type: MustBe!("WWHRS_Instantaneous"),
                cold_water_source: "header tank".into(),
                flow_rates: vec![5., 7., 9., 11., 13.],
                system_a_efficiencies: None,
                system_a_utilisation_factor: None,
                system_b_efficiencies: None,
                system_b_utilisation_factor: None,
                system_c_efficiencies: None,
                system_c_utilisation_factor: None,
                system_b_efficiency_factor: Default::default(),
                system_c_efficiency_factor: Default::default(),
            };

            assert!(wwhrs.validate().is_err());
        }
    }

    mod building_element {
        use super::*;

        mod common {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::Opaque {
                    is_unheated_pitched_roof: None,
                    pitch: 90.,
                    orientation360: Default::default(),
                    base_height: 0.0,
                    u_value_input: UValueInput::UValue { u_value: 0.3 },
                    areal_heat_capacity: 0.0,
                    mass_distribution_class: MassDistributionClass::D,
                    solar_absorption_coeff: 0.0,
                    area: 0.0,
                    width: 0.0,
                    height: 0.0,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::pitch_at_least_zero(json!({"pitch": -1})),
                case::pitch_at_most_zero(json!({"pitch": 181})),
                case::u_value_greater_than_zero(json!({"u_value": 0})),
                case::u_value_greater_than_zero(json!({"u_value": -0.5})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }

            // skipping test_u_value_optional as testing something a bit redundant
            // esp as cannot instantiate CommonBase object in Rust
        }

        mod not_ground {
            use super::*;

            #[fixture]
            fn valid_example_with_thermal_resistance() -> JsonValue {
                serde_json::to_value(BuildingElement::Opaque {
                    is_unheated_pitched_roof: None,
                    pitch: 60.,
                    orientation360: Default::default(),
                    base_height: 0.0,
                    u_value_input: UValueInput::ThermalResistanceConstruction {
                        thermal_resistance_construction: 4.0,
                    },
                    areal_heat_capacity: 0.0,
                    mass_distribution_class: MassDistributionClass::D,
                    solar_absorption_coeff: 0.0,
                    area: 0.0,
                    width: 0.0,
                    height: 0.0,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::u_value_or_thermal_resistance_construction_required(json!({"u_value": null, "thermal_resistance_construction": null})
                ),
                case::thermal_resistance_construction_greater_than_zero(json!({"thermal_resistance_construction": 0})
                ),
                case::thermal_resistance_construction_greater_than_zero(json!({"thermal_resistance_construction": -1.0})
                ),
            )]
            fn test_validate(valid_example_with_thermal_resistance: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(
                    valid_example_with_thermal_resistance,
                    inputs,
                );
            }
        }

        mod not_transparent {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::Opaque {
                    is_unheated_pitched_roof: None,
                    pitch: 60.,
                    orientation360: Default::default(),
                    base_height: 0.0,
                    u_value_input: UValueInput::ThermalResistanceConstruction {
                        thermal_resistance_construction: 4.0,
                    },
                    areal_heat_capacity: 15000.0,
                    mass_distribution_class: MassDistributionClass::I,
                    solar_absorption_coeff: 0.0,
                    area: 25.0,
                    height: 5.,
                    width: 5.,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::area_greater_than_zero(json!({"area": 0})),
                case::area_greater_than_zero(json!({"area": -5})),
                case::areal_heat_capacity_greater_than_zero(json!({"areal_heat_capacity": 0})),
                case::areal_heat_capacity_greater_than_zero(json!({"areal_heat_capacity": -1000})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }

            // skipping other python tests here as redundant
        }

        mod exposed_to_solar_radiation {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::Opaque {
                    is_unheated_pitched_roof: None,
                    pitch: 60.,
                    orientation360: 0.0.into(),
                    base_height: 0.5,
                    u_value_input: UValueInput::ThermalResistanceConstruction {
                        thermal_resistance_construction: 4.0,
                    },
                    areal_heat_capacity: 15000.0,
                    mass_distribution_class: MassDistributionClass::I,
                    solar_absorption_coeff: 0.0,
                    area: 24.0,
                    height: 3.0,
                    width: 8.0,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::orientation360_at_least_zero(json!({"orientation360": -1})),
                case::orientation360_at_most_360(json!({"orientation360": 361})),
                case::base_height_at_least_zero(json!({"base_height": -0.5})),
                case::height_greater_than_zero(json!({"height": 0})),
                case::height_greater_than_zero(json!({"height": -1.0})),
                case::width_greater_than_zero(json!({"width": 0})),
                case::width_greater_than_zero(json!({"width": -2.0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }
        }

        mod transparent {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::Transparent {
                    u_value_input: UValueInput::ThermalResistanceConstruction {
                        thermal_resistance_construction: 0.74,
                    },
                    pitch: 45.,
                    orientation360: 180.0.into(),
                    g_value: 1.,
                    frame_area_fraction: 0.25,
                    base_height: 10.,
                    height: 10.,
                    width: 5.,
                    window_part_list: vec![WindowPart {
                        free_area_height: 1.6,
                        max_window_open_area: 3.,
                        mid_height: 40.,
                    }],
                    shading: vec![],
                    control_window_openable: None,
                    treatment: None,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::sum_of_max_window_open_area_across_window_parts_at_most_glazed_area(json!({
                    "window_part_list": [
                        {"free_area_height": 1.6, "mid_height": 40, "max_window_open_area": 9999},
                    ],
                    "width": 5,
                    "height": 10,
                })),
                case::sum_of_max_window_open_area_across_window_parts_at_most_glazed_area_for_more_than_one_part(json!({
                    "window_part_list": [
                        {"free_area_height": 1.6, "mid_height": 40, "max_window_open_area": 40},
                        {"free_area_height": 1.6, "mid_height": 40, "max_window_open_area": 30},
                    ],
                    "width": 6,
                    "height": 10,
                })),
                case::free_area_height_of_each_window_part_at_most_element_height(json!({
                    "height": 2,
                            "window_part_list": [
                                {
                                    "free_area_height": 2.5,
                                    "mid_height": 40,
                                    "max_window_open_area": 3,
                                },
                            ],
                })),
                case::base_height_at_least_zero(json!({"base_height": -1})),
                case::g_value_at_least_zero(json!({"g_value": -1})),
                case::thermal_resistance_construction_greater_than_zero(json!({"thermal_resistance_construction": 0})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }

            #[rstest]
            /// A full-height opening (free area height equal to the element height) is
            /// permitted.
            fn test_free_area_height_equal_to_element_height_allowed(valid_example: JsonValue) {
                let mut under_test = valid_example;
                under_test["height"] = json!(2);
                under_test["window_part_list"] =
                    json!([{"free_area_height": 2, "mid_height": 40, "max_window_open_area": 3}]);

                let building_element: BuildingElement = serde_json::from_value(under_test).unwrap();

                if let BuildingElement::Transparent {
                    window_part_list, ..
                } = building_element
                {
                    assert!(!window_part_list.is_empty());
                    assert_eq!(window_part_list[0].free_area_height, 2.);
                } else {
                    panic!("Expected BuildingElement::Transparent");
                }
            }

            #[rstest]
            /// A free area height marginally above the element height (within the
            /// validator's float tolerance) is treated as full-height, not rejected.
            fn test_free_area_height_within_tolerance_of_element_height_allowed(
                valid_example: JsonValue,
            ) {
                let mut under_test = valid_example;

                let free_area_height = 2. + 1e-11;

                under_test["height"] = json!(2);
                under_test["window_part_list"] = json!([{"free_area_height": free_area_height, "mid_height": 40, "max_window_open_area": 3}]);

                let building_element: BuildingElement = serde_json::from_value(under_test).unwrap();

                if let BuildingElement::Transparent {
                    window_part_list, ..
                } = building_element
                {
                    assert!(!window_part_list.is_empty());
                    assert_eq!(window_part_list[0].free_area_height, free_area_height);
                } else {
                    panic!("Expected BuildingElement::Transparent");
                }
            }

            #[rstest]
            /// A summed openable area marginally above the glazed area (within the
            /// validator's float tolerance) is permitted, not rejected.
            fn test_max_window_open_area_within_tolerance_of_glazed_area_allowed(
                valid_example: JsonValue,
            ) {
                let mut under_test = valid_example;

                let max_window_open_area = 50. + 1e-11;

                under_test["height"] = json!(10);
                under_test["width"] = json!(5);
                under_test["window_part_list"] = json!([
                    {
                        "free_area_height": 1.6,
                        "mid_height": 40,
                        "max_window_open_area": max_window_open_area,
                    },
                ]);

                let building_element: BuildingElement = serde_json::from_value(under_test).unwrap();

                if let BuildingElement::Transparent {
                    window_part_list, ..
                } = building_element
                {
                    assert!(!window_part_list.is_empty());
                    assert_eq!(
                        window_part_list[0].max_window_open_area,
                        max_window_open_area
                    );
                } else {
                    panic!("Expected BuildingElement::Transparent");
                }
            }

            #[rstest]
            /// A fixed pane (no openable sections) cannot carry a window opening control.
            fn test_validate_openable_control_without_openable_sections(valid_example: JsonValue) {
                let mut under_test = valid_example;
                under_test["window_part_list"] = serde_json::json!([]);
                under_test["Control_WindowOpenable"] = json!("window_open_ctrl");

                let building_element =
                    serde_json::from_value::<BuildingElement>(under_test).unwrap();

                assert!(
                    building_element.validate().is_err(),
                    "Control_WindowOpenable cannot be set on a window with no openable sections"
                );
            }

            #[rstest]
            /// A window opening control is permitted when openable sections exist.
            fn test_openable_control_allowed_with_openable_sections(valid_example: JsonValue) {
                let mut under_test = valid_example;

                under_test["Control_WindowOpenable"] = json!("window_open_ctrl");

                let building_element =
                    serde_json::from_value::<BuildingElement>(under_test).unwrap();

                if let BuildingElement::Transparent {
                    control_window_openable: Some(control_window_openable),
                    ..
                } = building_element
                {
                    assert_eq!(control_window_openable, "window_open_ctrl");
                } else {
                    panic!();
                }
            }

            #[rstest]
            /// A fixed (non-openable) window has no openable sections, so an empty
            /// window_part_list is valid.
            fn test_window_part_list_may_be_empty(valid_example: JsonValue) {
                let mut under_test = valid_example;

                under_test["window_part_list"] = serde_json::json!([]);

                let building_element =
                    serde_json::from_value::<BuildingElement>(under_test).unwrap();

                if let BuildingElement::Transparent {
                    window_part_list, ..
                } = building_element
                {
                    assert!(window_part_list.is_empty());
                } else {
                    panic!();
                }
            }

            #[rstest]
            /// `window_part_list` is optional; omitting it yields an empty list.
            fn test_window_part_list_defaults_to_empty_when_omitted(valid_example: JsonValue) {
                let mut under_test = valid_example;

                under_test
                    .as_object_mut()
                    .unwrap()
                    .remove("window_part_list");

                let building_element =
                    serde_json::from_value::<BuildingElement>(under_test).unwrap();

                if let BuildingElement::Transparent {
                    window_part_list, ..
                } = building_element
                {
                    assert!(window_part_list.is_empty());
                } else {
                    panic!();
                }
            }
        }

        mod opaque {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::Opaque {
                    is_unheated_pitched_roof: None,
                    solar_absorption_coeff: 0.8,
                    u_value_input: UValueInput::UValue { u_value: 1.2 },
                    pitch: 1.2,
                    orientation360: 180.0.into(),
                    base_height: 10.,
                    area: 24.0,
                    height: 3.0,
                    width: 8.0,
                    areal_heat_capacity: 15000.,
                    mass_distribution_class: MassDistributionClass::I,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::base_height_at_least_zero(json!({"base_height": -1})),
                case::solar_absorption_coeff_at_least_zero(json!({"solar_absorption_coeff": -1})),
                case::solar_absorption_coeff_at_most_one(json!({"solar_absorption_coeff": 2})),
                case::thermal_resistance_construction_greater_than_zero(json!({"thermal_resistance_construction": 0, "u_value": null})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }
        }

        mod adjacent_conditioned {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::AdjacentConditionedSpace {
                    area: 20.0,
                    u_value_input: UValueInput::UValue { u_value: 1.2 },
                    pitch: 1.2,
                    areal_heat_capacity: 15000.,
                    mass_distribution_class: MassDistributionClass::I,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::thermal_resistance_construction_greater_than_zero(json!({"thermal_resistance_construction": 0, "u_value": null})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }
        }

        mod adjacent_unconditioned {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::AdjacentUnconditionedSpace {
                    area: 20.0,
                    u_value_input: UValueInput::UValue { u_value: 0.7 },
                    pitch: 1.2,
                    areal_heat_capacity: 15000.,
                    mass_distribution_class: MassDistributionClass::I,
                    thermal_resistance_unconditioned_space: 1.3,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::thermal_resistance_construction_greater_than_zero(json!({"thermal_resistance_construction": 0, "u_value": null})
                ),
                case::thermal_resistance_unconditioned_space_greater_than_zero(json!({"thermal_resistance_unconditioned_space": 0})
                ),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<BuildingElement>(valid_example, inputs);
            }
        }

        mod party_wall {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(BuildingElement::PartyWall {
                    area: 15.0,
                    u_value_input: UValueInput::UValue { u_value: 0.3 },
                    pitch: 90.,
                    areal_heat_capacity: 120000.,
                    mass_distribution_class: MassDistributionClass::I,
                    party_wall_cavity_data: PartyWallCavityData::UnfilledSealed {
                        party_wall_lining_type: PartyWallLiningType::DryLined,
                    },
                })
                .unwrap()
            }

            // test_invalid_party_wall_lining_type_raises_error is expressed in type system

            #[rstest]
            fn test_party_wall_lining_type_provided(mut valid_example: JsonValue) {
                valid_example["party_wall_cavity_type"] = "unfilled_unsealed".into();
                valid_example["party_wall_lining_type"] = ().into();

                assert!(serde_json::from_value::<BuildingElement>(valid_example).is_err());
            }

            // test_defined_resistance_without_thermal_resistance_raises_error error is expressed in type system
        }

        mod ground {
            use super::*;

            mod suspended_floor {
                use super::*;

                #[fixture]
                fn valid_example() -> JsonValue {
                    serde_json::to_value(BuildingElement::Ground {
                        area: 200.,
                        total_area: 210.,
                        pitch: 1.2,
                        u_value: 0.7,
                        thermal_resistance_floor_construction: 0.2,
                        areal_heat_capacity: 1.2,
                        mass_distribution_class: MassDistributionClass::I,
                        perimeter: 100.,
                        psi_wall_floor_junc: 0.4,
                        thickness_walls: 20.,
                        floor_data: FloorData::SuspendedFloor {
                            height_upper_surface: 0.5,
                            thermal_transmission_walls: 1.5,
                            area_per_perimeter_vent: 0.0015,
                            shield_fact_location: WindShieldLocation::Average.into(),
                            thermal_resistance_of_insulation: 0.5,
                            control_smart_air_brick: None,
                            vents_open_during_airtightness_test: None,
                        },
                    })
                    .unwrap()
                }

                #[rstest(inputs,
                    case::area_per_perimeter_vent_greater_than_zero(json!({"area_per_perimeter_vent": 0, "u_value": null})
                    ),
                    case::thermal_transm_walls_greater_than_zero(json!({"thermal_transm_walls": 0, "u_value": null})
                    ),
                    case::thermal_resist_insul_at_least_zero(json!({"thermal_resist_insul": -0.5})
                    ),
                    case::area_greater_than_zero(json!({"area": 0})),
                    case::thickness_walls_greater_than_zero(json!({"thickness_walls": 0})),
                    case::total_area_greater_than_zero(json!({"total_area": 0})),
                    case::perimeter_greater_than_zero(json!({"perimeter": 0})),
                    case::areal_heat_capacity_greater_than_zero(json!({"areal_heat_capacity": 0})),
                    case::thermal_resistance_floor_construction_greater_than_zero(json!({"thermal_resistance_floor_construction": 0})
                    ),
                    case::u_value_greater_than_zero(json!({"u_value": 0})),
                    case::pitch_at_least_zero(json!({"pitch": -1})),
                    case::pitch_at_most_zero(json!({"pitch": 181})),
                )]
                fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                    assert_range_constraints::<BuildingElement>(valid_example, inputs);
                }

                #[rstest]
                /// Test that Control_smart_air_brick requires vents_open_during_airtightness_test
                fn test_validate_smart_air_brick_requires_vents_open_flag(
                    valid_example: JsonValue,
                ) {
                    let mut modified_input = valid_example;
                    modified_input["Control_smart_air_brick"] = "some_control".into();
                    modified_input["vents_open_during_airtightness_test"] = JsonValue::Null;

                    let element: BuildingElement = serde_json::from_value(modified_input).unwrap();

                    assert!(element.validate().is_err());
                }
            }

            mod heated_basement {
                use super::*;

                #[fixture]
                fn valid_example() -> JsonValue {
                    serde_json::to_value(BuildingElement::Ground {
                        area: 200.,
                        total_area: 210.,
                        pitch: 1.2,
                        u_value: 0.7,
                        thermal_resistance_floor_construction: 0.2,
                        areal_heat_capacity: 1.2,
                        mass_distribution_class: MassDistributionClass::I,
                        perimeter: 100.,
                        psi_wall_floor_junc: 0.4,
                        thickness_walls: 20.,
                        floor_data: FloorData::HeatedBasement {
                            depth_basement_floor: 10.,
                            thermal_resistance_of_basement_walls: 0.15,
                        },
                    })
                    .unwrap()
                }

                #[rstest(inputs,
                    case::thermal_resist_walls_base_greater_than_zero(json!({"thermal_resist_walls_base": 0, "u_value": null})
                    ),
                    case::depth_basement_floor_greater_than_zero(json!({"depth_basement_floor": 0, "u_value": null})
                    ),
                )]
                fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                    assert_range_constraints::<BuildingElement>(valid_example, inputs);
                }
            }

            mod unheated_basement {
                use super::*;

                #[fixture]
                fn valid_example() -> JsonValue {
                    serde_json::to_value(BuildingElement::Ground {
                        area: 200.,
                        total_area: 210.,
                        pitch: 1.2,
                        u_value: 0.7,
                        thermal_resistance_floor_construction: 0.2,
                        areal_heat_capacity: 1.2,
                        mass_distribution_class: MassDistributionClass::I,
                        perimeter: 100.,
                        psi_wall_floor_junc: 0.4,
                        thickness_walls: 20.,
                        floor_data: FloorData::UnheatedBasement {
                            thermal_transmittance_of_floor_above_basement: 1.2,
                            thermal_transmission_walls: 0.15,
                            depth_basement_floor: 10.,
                            height_basement_walls: 10.,
                            thermal_resistance_of_basement_walls: 0.15,
                        },
                    })
                    .unwrap()
                }

                #[rstest(inputs,
                    case::thermal_resist_walls_base_greater_than_zero(json!({"thermal_resist_walls_base": 0, "u_value": null})
                    ),
                    case::thermal_transm_envi_base_greater_than_zero(json!({"thermal_transm_envi_base": 0, "u_value": null})
                    ),
                    case::thermal_transm_walls_greater_than_zero(json!({"thermal_transm_walls": 0, "u_value": null})
                    ),
                    case::depth_basement_floor_greater_than_zero(json!({"depth_basement_floor": 0, "u_value": null})
                    ),
                    case::height_basement_walls_greater_than_zero(json!({"height_basement_walls": 0, "u_value": null})
                    ),
                )]
                fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                    assert_range_constraints::<BuildingElement>(valid_example, inputs);
                }
            }
        }
    }

    mod fancoil_test_data {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(FancoilTestData {
                fan_speed_data: vec![
                    FanSpeedData {
                        temperature_diff: 80.0,
                        power_output: vec![2.7, 3.6, 5., 5.3, 6.2, 7.4],
                    },
                    FanSpeedData {
                        temperature_diff: 70.0,
                        power_output: vec![2.3, 3.1, 4.2, 4.5, 5.3, 6.3],
                    },
                    FanSpeedData {
                        temperature_diff: 60.0,
                        power_output: vec![1.9, 2.6, 3.5, 3.8, 4.4, 5.3],
                    },
                    FanSpeedData {
                        temperature_diff: 50.0,
                        power_output: vec![1.5, 2., 2.8, 3., 3.5, 4.2],
                    },
                    FanSpeedData {
                        temperature_diff: 40.0,
                        power_output: vec![1.1, 1.5, 2.05, 2.25, 2.6, 3.15],
                    },
                    FanSpeedData {
                        temperature_diff: 30.0,
                        power_output: vec![0.7, 0.97, 1.32, 1.49, 1.7, 2.09],
                    },
                    FanSpeedData {
                        temperature_diff: 20.0,
                        power_output: vec![0.3, 0.44, 0.59, 0.73, 0.8, 1.03],
                    },
                    FanSpeedData {
                        temperature_diff: 10.0,
                        power_output: vec![0., 0., 0., 0., 0., 0.],
                    },
                ],
                fan_power_w: vec![15., 19., 25., 33., 43., 56.],
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::fan_speed_lists_have_same_length(json!({
                    "fan_speed_data": [
                        {"temperature_diff": 80.0, "power_output": [2, 4, 6, 8, 9, 11]},
                        {"temperature_diff": 70.0, "power_output": [2, 4, 6, 8, 9]},
                    ]
                })),
            case::fan_power_list_same_length_as_fan_speed_lists(json!({
                    "fan_speed_data": [
                        {"temperature_diff": 80.0, "power_output": [2, 4, 6, 8, 9]},
                        {"temperature_diff": 70.0, "power_output": [2, 4, 6, 8, 9]},
                    ],
                    "fan_power_W": [15, 19, 25, 33, 43, 56],
                })),
            case::fan_power_greater_than_zero(json!({"fan_power_W": [0]})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<FancoilTestData>(valid_example, inputs);
        }
    }

    mod appliance_gains {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ApplianceGainsDetails {
                events: None,
                standby: None,
                energy_supply: "mains elec".into(),
                gains_fraction: 0.8,
                load_shifting: None,
                priority: None,
                schedule: None,
                start_day: 0,
                time_series_step: 1.0,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::standby_at_least_zero(json!({"Standby": -1})),
            case::gains_fraction_at_most_one(json!({"gains_fraction": 2})),
            case::gains_fraction_at_least_zero(json!({"gains_fraction": -1})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ApplianceGainsDetails>(valid_example, inputs);
        }
    }

    mod boiler_cost_schedule_hybrid {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(BoilerCostScheduleHybrid {
                cost_schedule_boiler: NumericSchedule {
                    main: vec![],
                    references: IndexMap::default(),
                },
                cost_schedule_hp: NumericSchedule {
                    main: vec![],
                    references: IndexMap::default(),
                },
                cost_schedule_start_day: 0,
                cost_schedule_time_series_step: 1.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::cost_schedule_start_day_at_least_zero(json!({"cost_schedule_start_day": -1})),
            case::cost_schedule_start_day_at_most_365(json!({"cost_schedule_start_day": 366})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<BoilerCostScheduleHybrid>(valid_example, inputs);
        }
    }

    mod external_conditions {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ExternalConditionsInput {
                air_temperatures: None,
                diffuse_horizontal_radiation: None,
                direct_beam_conversion_needed: None,
                direct_beam_radiation: None,
                latitude: None,
                longitude: None,
                shading_segments: None,
                solar_reflectivity_of_ground: None,
                wind_directions: None,
                wind_speeds: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::air_temperatures_should_be_at_least_absolute_zero(json!({"air_temperatures": [-274]})
            ),
            case::latitude_should_be_at_least_minus_90(json!({"latitude": -91})),
            case::latitude_should_be_at_most_90(json!({"latitude": 91})),
            case::longitude_should_be_at_least_minus_180(json!({"latitude": -181})),
            case::longitude_should_be_at_most_180(json!({"latitude": 181})),
            case::solar_reflectivity_of_ground_should_be_at_least_zero(json!({"solar_reflectivity_of_ground": [-1]})
            ),
            case::solar_reflectivity_of_ground_should_be_at_most_one(json!({"solar_reflectivity_of_ground": [2]})
            ),
            case::wind_speeds_should_be_at_least_zero(json!({"wind_speeds": [-1]})),
            case::diffuse_horizontal_radiation_should_be_at_least_zero(json!({"diffuse_horizontal_radiation": [-1]})
            ),
            case::direct_beam_radiation_should_be_at_least_zero(json!({"direct_beam_radiation": [-1]})
            ),
            case::wind_directions_should_be_at_least_zero(json!({"wind_directions": [-1]})),
            case::wind_directions_should_be_at_most_360(json!({"wind_directions": [361]})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ExternalConditionsInput>(valid_example, inputs);
        }

        #[rstest]
        fn test_are_all_fields_set() {
            let valid_example = ExternalConditionsInput {
                air_temperatures: Some(vec![0.; 8760]),
                diffuse_horizontal_radiation: Some(vec![0.; 8760]),
                direct_beam_conversion_needed: false.into(),
                direct_beam_radiation: Some(vec![0.; 8760]),
                latitude: Some(13.9),
                longitude: Some(34.2),
                shading_segments: Some(vec![]),
                solar_reflectivity_of_ground: Some(vec![0.; 8760]),
                wind_directions: Some(vec![0.0.into(); 8760]),
                wind_speeds: Some(vec![0.; 8760]),
            };
            assert!(valid_example.are_all_fields_set());

            let invalid_example = ExternalConditionsInput {
                air_temperatures: None,
                diffuse_horizontal_radiation: None,
                direct_beam_conversion_needed: None,
                direct_beam_radiation: None,
                latitude: None,
                longitude: None,
                shading_segments: None,
                solar_reflectivity_of_ground: None,
                wind_directions: None,
                wind_speeds: None,
            };
            assert!(!invalid_example.are_all_fields_set());
        }

        #[test]
        fn test_are_all_fields_set_invalid_lengths1() {
            let valid_example = ExternalConditionsInput {
                air_temperatures: Some(vec![0.; 8760]),
                diffuse_horizontal_radiation: Some(vec![0.; 8760]),
                direct_beam_conversion_needed: false.into(),
                direct_beam_radiation: Some(vec![0.; 8760]),
                latitude: Some(13.9),
                longitude: Some(34.2),
                shading_segments: Some(vec![]),
                solar_reflectivity_of_ground: Some(vec![0.; 8760]),
                wind_directions: Some(vec![0.0.into(); 8760]),
                wind_speeds: Some(vec![0.; 8760]),
            };

            for field in [
                "air_temperatures",
                "wind_speeds",
                "wind_directions",
                "diffuse_horizontal_radiation",
                "direct_beam_radiation",
                "solar_reflectivity_of_ground",
            ] {
                let mut input = serde_json::to_value(valid_example.clone()).unwrap();
                input[field] = [0.0].into();
                let new_input = serde_json::from_value::<ExternalConditionsInput>(input).unwrap();
                assert!(!new_input.are_all_fields_set());
            }
        }
    }

    mod heat_pump_buffer_tank {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(HeatPumpBufferTank {
                daily_losses: 1.68,
                volume: 40.,
                pump_fixed_flow_rate: 15.,
                pump_power_at_flow_rate: 0.04,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::daily_losses_greater_than_zero(json!({"daily_losses": 0})),
            case::pump_fixed_flow_rate_greater_than_zero(json!({"pump_fixed_flow_rate": 0})),
            case::pump_power_at_flow_rate_greater_than_zero(json!({"pump_power_at_flow_rate": 0})),
            case::volume_greater_than_zero(json!({"volume": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<HeatPumpBufferTank>(valid_example, inputs);
        }
    }

    mod heat_pump_hot_water_only_test_datum {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(HeatPumpHotWaterOnlyTestDatum {
                cop_dhw: 2.5,
                hw_tapping_prof_daily_total: 5.8,
                energy_input_measured: 2.4,
                power_standby: 0.012,
                hw_vessel_loss_daily: 2.0,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::cop_dhw_greater_than_zero(json!({"cop_dhw": 0})),
            case::energy_input_measured_greater_than_zero(json!({"energy_input_measured": 0})),
            case::hw_tapping_prof_daily_total_greater_than_zero(json!({"hw_tapping_prof_daily_total": 0})
            ),
            case::hw_vessel_loss_daily_greater_than_zero(json!({"hw_vessel_loss_daily": 0})),
            case::power_standby_greater_than_zero(json!({"power_standby": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<HeatPumpHotWaterOnlyTestDatum>(valid_example, inputs);
        }
    }

    mod infiltration_ventilation {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(InfiltrationVentilation {
                vent_adjust_controls: VentAdjustControlReferences::Bounded {
                    control_vent_adjust_max: None,
                    control_vent_adjust_min: None,
                },
                control_window_adjust: None,
                leaks: VentilationLeaks {
                    ventilation_zone_height: 6.,
                    test_pressure: 50.,
                    test_result: 1.2,
                    env_area: 220.,
                },
                mechanical_ventilation: IndexMap::default(),
                vents: IndexMap::default(),
                ach_max_static_calcs: None,
                ach_min_static_calcs: None,
                altitude: 10.,
                cross_vent_possible: true,
                shield_class: VentilationShieldClass::Shielded,
                terrain_class: TerrainClass::Urban,
                ventilation_zone_base_height: 10.,
                vent_opening_ratio_init: None,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::ach_max_static_calcs_at_least_zero(json!({"ach_max_static_calcs": -1})),
            case::ach_min_static_calcs_at_least_zero(json!({"ach_min_static_calcs": -1})),
            case::vent_opening_ratio_init_at_least_zero(json!({"vent_opening_ratio_init": -1})),
            case::vent_opening_ratio_init_at_most_zero(json!({"vent_opening_ratio_init": 2})),
            // case::min_not_set_if_ventadjust_set(json!({"Control_VentAdjust": "vent_adjust", "Control_VentAdjustMin": "vent_adjust_min"})
            // ),
            // case::max_not_set_if_ventadjust_set(json!({"Control_VentAdjust": "vent_adjust", "Control_VentAdjustMax": "vent_adjust_max"})
            // ), // these checks won't work BUT the Control_VentAdjust field will be read and the min/max fields will be ignored - furthermore this may be expected to be caught with a schema check
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<InfiltrationVentilation>(valid_example, inputs);
        }
    }

    mod zone {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(ZoneInput {
                building_elements: Default::default(),
                space_cool_system: Default::default(),
                space_heat_system: Default::default(),
                thermal_bridging: ThermalBridging::Number(1.9),
                area: 200.,
                temp_setpnt_basis: None,
                temp_setpnt_init: 10.,
                volume: 100.,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::area_greater_than_zero(json!({"area": 0})),
            case::volume_greater_than_zero(json!({"volume": 0})),
            case::temp_setpnt_init_at_least_absolute_zero(json!({"temp_setpnt_init": -274})),
            case::space_heat_system_list_does_not_allow_duplicates(json!({"SpaceHeatSystem": ["mains", "mains", "other"]})
            ),
            case::space_cool_system_list_does_not_allow_duplicates(json!({"SpaceCoolSystem": ["mains", "mains", "other"]})
            ),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<ZoneInput>(valid_example, inputs);
        }

        // not implementing tests for duplicate elements as this is not expected given using set structures

        /// A zone with no system omits the field or gives null; an empty list names no system.
        #[rstest]
        #[case("SpaceHeatSystem")]
        #[case("SpaceCoolSystem")]
        fn test_validate_system_list_not_empty(mut valid_example: JsonValue, #[case] field: &str) {
            valid_example[field] = json!([]);

            let zone: ZoneInput = serde_json::from_value(valid_example).unwrap();
            assert!(zone.validate().is_err());
        }

        #[rstest]
        #[case("SpaceHeatSystem")]
        #[case("SpaceCoolSystem")]
        fn test_single_item_system_list_accepted(
            mut valid_example: JsonValue,
            #[case] field: &str,
        ) {
            valid_example[field] = json!(["main"]);

            let zone: ZoneInput = serde_json::from_value(valid_example).unwrap();
            assert!(zone.validate().is_ok());
        }
    }

    mod window_treatment {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(WindowTreatment {
                treatment_type: WindowTreatmentType::Curtains,
                controls: WindowTreatmentControl::AutoMotorised,
                delta_r: 10.,
                trans_red: 0.3,
                control_closing_irrad: None,
                control_opening_irrad: None,
                control_open: None,
                is_open: None,
                opening_delay_hrs: 0.0, // valid value for field we are marking as required
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::trans_red_at_least_zero(json!({"trans_red": -1})),
            case::trans_red_at_most_one(json!({"trans_red": 2})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<WindowTreatment>(valid_example, inputs);
        }
    }

    mod air_terminal_device {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(AirTerminalDevice {
                area_cm2: 100.,
                pressure_difference_ref: 1.2,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::area_cm2_greater_than_zero(json!({"area_cm2": 0})),
            case::pressure_difference_ref_greater_than_zero(json!({"pressure_difference_ref": 0})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<AirTerminalDevice>(valid_example, inputs);
        }
    }

    mod edge_insulation {
        use super::*;

        mod horizontal {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(EdgeInsulation::Horizontal {
                    width: 10.,
                    edge_thermal_resistance: 1.2,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::edge_thermal_resistance_greater_than_zero(json!({"edge_thermal_resistance": 0})
                ),
                case::width_greater_than_zero(json!({"width": 0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<EdgeInsulation>(valid_example, inputs);
            }
        }

        mod vertical {
            use super::*;

            #[fixture]
            fn valid_example() -> JsonValue {
                serde_json::to_value(EdgeInsulation::Vertical {
                    depth: 10.,
                    edge_thermal_resistance: 1.2,
                })
                .unwrap()
            }

            #[rstest(inputs,
                case::edge_thermal_resistance_greater_than_zero(json!({"edge_thermal_resistance": 0})
                ),
                case::depth_greater_than_zero(json!({"depth": 0})),
            )]
            fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
                assert_range_constraints::<EdgeInsulation>(valid_example, inputs);
            }
        }
    }

    mod window_part {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(WindowPart {
                mid_height: 1.5,
                free_area_height: 1.6,
                max_window_open_area: 0.8,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::free_area_height_at_least_zero(json!({"free_area_height": -1})
            ),
            case::max_window_open_area_at_least_zero(json!({"max_window_open_area": -1})
            ),
            case::mid_height_greater_than_zero(json!({"mid_height": 0})
            ),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<WindowPart>(valid_example, inputs);
        }
    }

    mod heat_pump_test_datum {
        use super::*;

        #[fixture]
        fn valid_example() -> JsonValue {
            serde_json::to_value(HeatPumpTestDatum {
                air_flow_rate: None,
                capacity: 10.,
                cop: 1.2,
                design_flow_temp: 12.,
                eahp_mixed_ext_air_ratio: None,
                temp_outlet: 12.,
                temp_source: 13.,
                temp_test: 14.,
                test_letter: TestLetter::A,
            })
            .unwrap()
        }

        #[rstest(inputs,
            case::air_flow_rate_greater_than_zero(json!({"air_flow_rate": 0})),
            case::capacity_greater_than_zero(json!({"capacity": 0})),
            case::cop_greater_than_zero(json!({"cop": 0})),
            case::eahp_mixed_ext_air_ratio_at_least_zero(json!({"eahp_mixed_ext_air_ratio": -1})),
            case::eahp_mixed_ext_air_ratio_at_most_one(json!({"eahp_mixed_ext_air_ratio": 2})),
        )]
        fn test_validate_range_constraints(valid_example: JsonValue, inputs: JsonValue) {
            assert_range_constraints::<HeatPumpTestDatum>(valid_example, inputs);
        }
    }

    // test for ScheduleForDouble unnecessary as Rust guarantees constraint using type system

    // test for ScheduleRepeater unnecessary as `repeat` field uses usize type which cannot be negative

    // test for ControlCombinations unnecessary as asserted properties are enforced at type level
    // same applies for Schedule

    mod internal_gains {
        use super::*;

        #[rstest]
        fn test_cold_water_losses_access() {
            let internal_gains: InternalGains = serde_json::from_value(json!({
                "ColdWaterLosses": {"start_day": 1, "time_series_step": 1, "schedule": {"main": []}}
            }))
            .unwrap();

            assert!(internal_gains.contains_key("ColdWaterLosses"));
        }

        #[rstest]
        fn test_evaporative_losses_access() {
            let internal_gains: InternalGains = serde_json::from_value(json!({
                "EvaporativeLosses": {
                    "start_day": 1,
                    "time_series_step": 1,
                    "schedule": {"main": []},
                }
            }))
            .unwrap();

            assert!(internal_gains.contains_key("EvaporativeLosses"));
        }

        #[rstest]
        fn test_metabolic_gains_access() {
            let internal_gains: InternalGains = serde_json::from_value(json!({
                "metabolic gains": {"start_day": 1, "time_series_step": 1, "schedule": {"main": []}}
            }))
            .unwrap();

            assert!(internal_gains.contains_key("metabolic gains"));
        }

        #[rstest]
        fn test_other_access() {
            let internal_gains: InternalGains = serde_json::from_value(
                json!({"other": {"start_day": 1, "time_series_step": 1, "schedule": {"main": []}}}),
            )
            .unwrap();

            assert!(internal_gains.contains_key("other"));
        }

        #[rstest]
        fn test_total_internal_gains_access() {
            let internal_gains: InternalGains = serde_json::from_value(json!({
                "total internal gains": {
                    "start_day": 1,
                    "time_series_step": 1,
                    "schedule": {"main": []},
                }
            }))
            .unwrap();
            assert!(internal_gains.contains_key("total internal gains"));

            let internal_gains: InternalGains = serde_json::from_value(json!({
                "total_internal_gains": {
                    "start_day": 1,
                    "time_series_step": 1,
                    "schedule": {"main": []},
                }
            }))
            .unwrap();
            assert!(internal_gains.contains_key("total_internal_gains"));
        }
    }

    // no need to cover TestUniqueStringList as this is covered by unique_items constraint in serde_valid

    mod energy_supply_battery_diverter_fuel_check {
        use super::*;

        #[fixture]
        fn valid_battery() -> JsonValue {
            serde_json::to_value(ElectricBattery {
                capacity: 1.,
                charge_discharge_efficiency_round_trip: 0.8,
                battery_age: 1.,
                minimum_charge_rate_one_way_trip: 0.001,
                maximum_charge_rate_one_way_trip: 1.5,
                maximum_discharge_rate_one_way_trip: 1.25,
                battery_location: BatteryLocation::Outside,
                grid_charging_possible: true,
                grid_exporting_possible: Default::default(),
            })
            .unwrap()
        }

        #[fixture]
        fn valid_diverter() -> JsonValue {
            json!({
                "Controlmax": "diverter_ctrl",
                "HeatSource": "immersion",
            })
        }

        #[rstest]
        #[case(FuelType::Electricity)]
        #[case(FuelType::Custom)]
        fn test_battery_accepted_on_electric_supply(
            #[case] fuel_type: FuelType,
            valid_battery: JsonValue,
        ) {
            let supply = serde_json::from_value::<EnergySupplyDetails>(json!({
                "fuel": fuel_type,
                "is_export_capable": true,
                "ElectricBattery": valid_battery,
            }))
            .unwrap();
            assert!(supply.validate().is_ok());
        }

        #[rstest]
        #[case(FuelType::MainsGas)]
        #[case(FuelType::LpgBottled)]
        #[case(FuelType::LpgBulk)]
        #[case(FuelType::LpgCondition11F)]
        fn test_battery_rejected_on_non_electric_supply(
            #[case] fuel_type: FuelType,
            valid_battery: JsonValue,
        ) {
            if let Ok(energy_supply) = serde_json::from_value::<EnergySupplyDetails>(json!({
                "fuel": fuel_type,
                "is_export_capable": true,
                "ElectricBattery": valid_battery,
            })) {
                assert!(energy_supply.validate().is_err());
            }
        }

        #[rstest]
        fn test_diverter_rejected_on_non_electric_supply(valid_diverter: JsonValue) {
            if let Ok(energy_supply) = serde_json::from_value::<EnergySupplyDetails>(json!({
                "fuel": FuelType::MainsGas,
                "is_export_capable": false,
                "diverter": valid_diverter,
            })) {
                assert!(energy_supply.validate().is_err());
            }
        }

        // the upstream checks both are reported - we aren't (yet) so concerned with that
        #[rstest]
        fn test_battery_and_diverter_fail_when_both_set(
            valid_battery: JsonValue,
            valid_diverter: JsonValue,
        ) {
            if let Ok(energy_supply) = serde_json::from_value::<EnergySupplyDetails>(json!({
                "fuel": FuelType::MainsGas,
                "is_export_capable": false,
                "ElectricBattery": valid_battery,
                "diverter": valid_diverter,
            })) {
                assert!(energy_supply.validate().is_err());
            }
        }
    }

    fn add_gas_supply(supplies: &mut JsonValue, name: Option<&str>) {
        let name = name.unwrap_or("gas_supply");
        supplies["EnergySupply"][name] = json!({
            "fuel": FuelType::MainsGas,
            "is_export_capable": false,
        });
    }

    fn example_boiler(energy_supply: &str, energy_supply_aux: &str) -> JsonValue {
        json!({
            "type": "Boiler",
            "EnergySupply": energy_supply,
            "EnergySupply_aux": energy_supply_aux,
            "rated_power": 24.0,
            "efficiency_full_load": 0.891,
            "efficiency_part_load": 0.991,
            "boiler_location": "internal",
            "modulation_load": 0.3,
            "electricity_circ_pump": 0.06,
            "electricity_part_load": 0.0131,
            "electricity_full_load": 0.0388,
            "electricity_standby": 0.0244,
        })
    }

    fn add_custom_supply(supplies: &mut JsonValue, name: Option<&str>) {
        let name = name.unwrap_or("custom_supply");
        supplies["EnergySupply"][name] = json!({
            "fuel": "custom",
            "is_export_capable": false,
        });
    }

    fn example_hiu(energy_supply: &str) -> JsonValue {
        json!({
            "type": "HIU",
            "EnergySupply": energy_supply,
            "power_max": 3.0,
            "HIU_daily_loss": 0.8,
            "building_level_distribution_losses": 62,
            "power_circ_pump": 0.05,
            "power_aux": 0.08,
        })
    }

    fn example_point_of_use(energy_supply: &str) -> JsonValue {
        json!({
            "type": "PointOfUse",
            "efficiency": 1.0,
            "EnergySupply": energy_supply,
            "ColdWaterSource": "mains water",
            "setpoint_temp": 52,
        })
    }

    fn example_direct_electric_boiler(energy_supply: &str) -> JsonValue {
        json!({
            "type": "DirectElectricBoiler",
            "EnergySupply": energy_supply,
            "rated_power": 15.0,
            "electricity_circ_pump": 0.05,
            "electricity_standby": 0.01,
        })
    }

    fn example_dry_electric_underfloor_heater(energy_supply: &str, control: &str) -> JsonValue {
        json!({
            "type": "DryElectricUnderfloorHeating",
            "EnergySupply": energy_supply,
            "Control": control,
            "emitter_floor_area": 80.0,
            "c_per_m2": 0.014,
            "n": 1.02,
            "thermal_mass_per_m2": 0.01,
            "frac_convective": 0.4,
            "rated_power": 10.0,
        })
    }

    mod input_fuel_compatibility {
        use super::*;

        #[rstest]
        fn test_baseline_passes(baseline_demo_file_json: JsonValue) {
            let input: Input = serde_json::from_value(baseline_demo_file_json).unwrap();
            assert!(input.validate().is_ok());
        }

        #[rstest]
        fn test_instant_electric_heater_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["SpaceHeatSystem"]["main"]["EnergySupply"] = json!("gas_supply");
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_immersion_heater_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["HotWaterSource"]["hw cylinder"]["HeatSource"]["immersion"]["EnergySupply"] =
                json!("gas_supply");
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_boiler_on_gas_accepted(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["HeatSourceWet"] = json!({
                "blr1": example_boiler("gas_supply", "mains elec")
            });
            let input: Input = serde_json::from_value(modified).unwrap();
            assert!(input.validate().is_ok());
        }

        #[rstest]
        fn test_boiler_on_electricity_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            modified["HeatSourceWet"] = json!({
                "blr1": example_boiler("mains elec", "mains elec")
            });
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_boiler_aux_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["HeatSourceWet"] = json!({
                "blr1": example_boiler("gas_supply", "gas_supply")
            });
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        // skipping test_multiple_mismatches_reported_together, though we expect they should be reported together

        #[rstest]
        fn test_custom_fuel_accepted_on_electric_system(baseline_demo_file_json: JsonValue) {
            // CUSTOM is treated as compatible with both electric-only and combustion
            // classes so users defining a fuel outside the built-in enum are not
            // blocked by this validator.
            let mut modified = baseline_demo_file_json;
            modified["EnergySupply"]["custom_supply"] = json!({
                "fuel": "custom",
                "is_export_capable": false,
            });
            modified["SpaceHeatSystem"]["main"]["EnergySupply"] = json!("custom_supply");
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_appliance_gains_on_gas_accepted(baseline_demo_file_json: JsonValue) {
            // Hobs and ovens can be gas-fuelled; ApplianceGains is intentionally
            // unconstrained so this must validate.
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            let first_appliance = modified["ApplianceGains"]
                .as_object()
                .unwrap()
                .keys()
                .next()
                .unwrap()
                .to_string();
            modified["ApplianceGains"][first_appliance]["EnergySupply"] = json!("gas_supply");
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_hiu_on_custom_accepted(baseline_demo_file_json: JsonValue) {
            // District-heat import has no built-in FuelType, so users declare it as
            // CUSTOM. An HIU with a CUSTOM supply must validate.
            let mut modified = baseline_demo_file_json;
            add_custom_supply(&mut modified, "heat network".into());
            modified["HeatSourceWet"] = json!({"HeatNetwork": example_hiu("heat network")});
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_hiu_on_electricity_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            modified["HeatSourceWet"] = json!({"HeatNetwork": example_hiu("mains elec")});
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_hiu_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["HeatSourceWet"] = json!({"HeatNetwork": example_hiu("gas_supply")});
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_point_of_use_on_electricity_accepted(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            modified["HotWaterSource"]["hw cylinder"] = json!(example_point_of_use("mains elec"));
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_point_of_use_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["HotWaterSource"]["hw cylinder"] = json!(example_point_of_use("gas_supply"));
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_point_of_use_on_custom_accepted(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_custom_supply(&mut modified, None);
            modified["HotWaterSource"]["hw cylinder"] =
                json!(example_point_of_use("custom_supply"));
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[fixture]
        fn heat_network_5g() -> JsonValue {
            let file = File::open("./examples/input/core/short/demo_heat_network_5G.json").unwrap();
            serde_json::from_reader(file).unwrap()
        }

        #[rstest]
        fn test_heat_pump_heat_network_on_custom_accepted(heat_network_5g: JsonValue) {
            let input: Input = serde_json::from_value(heat_network_5g).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_heat_pump_heat_network_on_electricity_rejected(heat_network_5g: JsonValue) {
            let mut demo = heat_network_5g;
            demo["EnergySupply"]["heat network"]["fuel"] = "electricity".into();
            if let Ok(input) = serde_json::from_value::<Input>(json!(demo)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_heat_pump_heat_network_on_gas_rejected(heat_network_5g: JsonValue) {
            let mut demo = heat_network_5g;
            demo["EnergySupply"]["heat network"]["fuel"] = "mains_gas".into();
            if let Ok(input) = serde_json::from_value::<Input>(json!(demo)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_direct_electric_boiler_on_electricity_accepted(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            modified["HeatSourceWet"] = json!({
                "deb1": example_direct_electric_boiler("mains elec")
            });
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_direct_electric_boiler_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["HeatSourceWet"] = json!({
                "deb1": example_direct_electric_boiler("gas_supply")
            });
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_dry_electric_underfloor_heater_on_electricity_accepted(
            baseline_demo_file_json: JsonValue,
        ) {
            let mut modified = baseline_demo_file_json;
            modified["SpaceHeatSystem"]["main"] = example_dry_electric_underfloor_heater(
                "mains elec",
                modified["SpaceHeatSystem"]["main"]["Control"]
                    .as_str()
                    .unwrap(),
            );
            let input: Input = serde_json::from_value(modified).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_dry_electric_underfloor_heater_on_gas_rejected(baseline_demo_file_json: JsonValue) {
            let mut modified = baseline_demo_file_json;
            add_gas_supply(&mut modified, None);
            modified["SpaceHeatSystem"]["main"] = example_dry_electric_underfloor_heater(
                "gas_supply",
                modified["SpaceHeatSystem"]["main"]["Control"]
                    .as_str()
                    .unwrap(),
            );
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }
    }

    mod zone_processing_order_validation {
        use super::*;

        // Validation of the declared zone processing order.
        //
        // The order in which zones are served by their heating systems is significant when
        // more than one zone is heated, because the zones may draw on a shared heat source
        // that cannot meet their combined demand. In that case the order must be declared
        // explicitly so results do not depend on the order zones happen to appear in the input.

        #[fixture]
        fn two_heated_zones_input() -> JsonValue {
            let file = include_str!("../examples/input/core/short/demo_hp.json");
            serde_json::from_str(file).unwrap()
        }

        #[rstest]
        fn test_declared_order_accepted(two_heated_zones_input: JsonValue) {
            // The shipped order is a permutation of the zones and validates.
            let input: Input = serde_json::from_value(two_heated_zones_input).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_order_required_when_more_than_one_zone_heated(
            mut two_heated_zones_input: JsonValue,
        ) {
            let modified = two_heated_zones_input.as_object_mut().unwrap();
            modified.remove("ZoneProcessingOrder");
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_duplicate_zone_rejected(two_heated_zones_input: JsonValue) {
            let first_zone = two_heated_zones_input["Zone"]
                .as_object()
                .unwrap()
                .keys()
                .next()
                .unwrap()
                .as_str()
                .to_string();
            let mut modified = two_heated_zones_input;
            modified["ZoneProcessingOrder"] = json!([&first_zone, &first_zone]);
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_unknown_zone_rejected(two_heated_zones_input: JsonValue) {
            let mut modified = two_heated_zones_input;
            let mut modified_order: Vec<String> = modified["ZoneProcessingOrder"]
                .as_array()
                .unwrap()
                .iter()
                .map(|s| s.as_str().unwrap().to_string())
                .collect();
            modified_order.push("no such zone".to_string());
            modified["ZoneProcessingOrder"] = json!(modified_order);
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_missing_zone_rejected(two_heated_zones_input: JsonValue) {
            let first_zone = two_heated_zones_input["Zone"]
                .as_object()
                .unwrap()
                .keys()
                .next()
                .unwrap()
                .as_str()
                .to_string();
            let mut modified = two_heated_zones_input;
            modified["ZoneProcessingOrder"] = json!([first_zone]);
            if let Ok(input) = serde_json::from_value::<Input>(json!(modified)) {
                assert!(input.validate().is_err());
            }
        }

        #[rstest]
        fn test_order_optional_when_single_zone() {
            // The baseline demo has a single zone, so there is no order to declare and the
            // field may be omitted without error.
            let file = File::open("./examples/input/core/short/demo.json").unwrap();
            let demo: JsonValue = serde_json::from_reader(file).unwrap();
            assert!(!demo
                .as_object()
                .unwrap()
                .contains_key("ZoneProcessingOrder"));
            assert_eq!(demo["Zone"].as_object().unwrap().len(), 1);
            let input = serde_json::from_value::<Input>(json!(demo)).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_order_optional_when_only_one_zone_heated(mut two_heated_zones_input: JsonValue) {
            // Two zones, but only one is heated and neither is cooled, so there is no processing
            // order to declare.
            let modified = two_heated_zones_input.as_object_mut().unwrap();
            modified.remove("ZoneProcessingOrder");
            let second_zone = modified["Zone"]
                .as_object()
                .unwrap()
                .keys()
                .nth(1)
                .unwrap()
                .as_str()
                .to_string();
            modified["Zone"][second_zone]["SpaceHeatSystem"] = json!(null);
            let input = serde_json::from_value::<Input>(json!(modified)).unwrap();
            input.validate().unwrap();
        }

        #[rstest]
        fn test_order_required_when_more_than_one_zone_cooled() {
            // Leave only one heated zone so the requirement can only come from cooling.
            let file = File::open(
                "./examples/input/core/short/demo_hp_with_setback_separate_ieh_plus_cooling.json",
            )
            .unwrap();
            let mut demo_value: JsonValue = serde_json::from_reader(file).unwrap();
            let demo = demo_value.as_object_mut().unwrap();
            demo.remove("ZoneProcessingOrder");
            let first_zone = demo["Zone"]
                .as_object()
                .unwrap()
                .keys()
                .next()
                .unwrap()
                .as_str()
                .to_string();
            demo["Zone"][first_zone]["SpaceHeatSystem"] = json!(null);
            assert!(
                demo["Zone"]
                    .as_object()
                    .unwrap()
                    .values()
                    .filter(|zone| !zone["SpaceHeatSystem"].is_null())
                    .count()
                    <= 1
            );
            assert!(
                demo["Zone"]
                    .as_object()
                    .unwrap()
                    .values()
                    .filter(|zone| !zone["SpaceCoolSystem"].is_null())
                    .count()
                    > 1
            );
            let input = serde_json::from_value::<Input>(json!(demo)).unwrap();
            assert!(input.validate().is_err());
        }
    }
}
