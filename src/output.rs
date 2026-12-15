use crate::corpus::{NumberOrDivisionByZero, ResultsAnnual, ResultsPerTimestep};
use crate::{EnergySupplyStatKey, StringOrNumber};
use arcstr::ArcStr;
#[cfg(test)]
use field_count::FieldCount;
use indexmap::IndexMap;
use itertools::Itertools;
use serde::{Deserialize, Serialize};
use serde_enum_str::{Deserialize_enum_str, Serialize_enum_str};
use std::borrow::Cow;
#[cfg(test)]
use strum_macros::{EnumCount as EnumCountMacro, EnumIter};

#[derive(Debug, Deserialize, Serialize)]
pub struct OutputStatic {
    /// Heat transfer coefficient (unit: W/K)
    pub heat_transfer_coefficient: f64,
    /// Heat loss parameter (unit: W/m².K)
    pub heat_loss_param: f64,
    /// Heat capacity parameter (unit: kJ/m².K)
    pub heat_capacity_param: f64,
    /// Heat loss form factor
    pub heat_loss_form_factor: f64,
    /// Internal air temperature (unit: ˚C)
    pub temperature_air_internal: f64,
    /// External air temperature (unit: ˚C)
    pub temperature_air_external: f64,
}

/// Zone output data. Each field is keyed by zone name.
/// These fields names are used in the core output file (substituting " " for "_")
#[derive(Debug, Deserialize, Serialize)]
#[cfg_attr(test, derive(FieldCount))]
pub struct OutputZoneData {
    // NB: Field order is important as it affects the output files.
    /// Internal gains (unit: W)
    pub internal_gains: IndexMap<ArcStr, Vec<f64>>,
    /// Solar gains (unit: W)
    pub solar_gains: IndexMap<ArcStr, Vec<f64>>,
    /// Operative temperature (unit: ˚C)
    pub operative_temp: IndexMap<ArcStr, Vec<f64>>,
    /// Internal air temperature (unit: ˚C)
    pub internal_air_temp: IndexMap<ArcStr, Vec<f64>>,
    /// Space heat demand (unit: kWh)
    pub space_heat_demand: IndexMap<ArcStr, Vec<f64>>,
    /// Space cool demand, as a negative value (unit: kWh)
    pub space_cool_demand: IndexMap<ArcStr, Vec<f64>>,
    /// Space heat demand still required to reach the heating setpoint once the output of every
    /// heating and cooling system serving the zone has been applied. Counted only while a heating
    /// system is in its required heating period, so setback and advanced start periods are excluded
    /// (unit: kWh)
    pub space_heat_demand_unmet: IndexMap<ArcStr, Vec<f64>>,
    /// Space cool demand still required to reach the cooling setpoint once the output of every
    /// heating and cooling system serving the zone has been applied, as a positive magnitude.
    /// Counted only while a cooling system is in its required cooling period, so setback and
    /// advanced start periods are excluded (unit: kWh)
    pub space_cool_demand_unmet: IndexMap<ArcStr, Vec<f64>>,
    /// Unmet space heat demand counted only where it rises from the previous timestep, so that a
    /// shortfall lasting several timesteps is counted once rather than in each of them. This is a
    /// lower bound on the energy needed to hold the setpoint: while a shortfall persists without
    /// deepening, nothing is counted, though holding the setpoint would still call for energy in
    /// each of those timesteps. space_heat_demand_unmet, and the _unmet_demand energy supply that
    /// accumulates it, count such a shortfall again in every timestep it lasts (unit: kWh)
    pub space_heat_demand_unmet_incremental: IndexMap<ArcStr, Vec<f64>>,
    /// Unmet space cool demand counted only where it rises from the previous timestep, so that a
    /// shortfall lasting several timesteps is counted once rather than in each of them, as a
    /// positive magnitude. This is a lower bound on the energy needed to hold the setpoint: while
    /// a shortfall persists without deepening, nothing is counted, though holding the setpoint
    /// would still call for energy in each of those timesteps. space_cool_demand_unmet, and the
    /// _unmet_demand energy supply that accumulates it, count such a shortfall again in every
    /// timestep it lasts (unit: kWh)
    pub space_cool_demand_unmet_incremental: IndexMap<ArcStr, Vec<f64>>,
}

impl OutputZoneData {
    pub(crate) fn ordered_values_for_zone(&self, zone: &str) -> [&[f64]; 10] {
        [
            &self.internal_gains[zone],
            &self.solar_gains[zone],
            &self.operative_temp[zone],
            &self.internal_air_temp[zone],
            &self.space_heat_demand[zone],
            &self.space_cool_demand[zone],
            &self.space_heat_demand_unmet[zone],
            &self.space_cool_demand_unmet[zone],
            &self.space_heat_demand_unmet_incremental[zone],
            &self.space_cool_demand_unmet_incremental[zone],
        ]
    }
}

pub(crate) const OUTPUT_ZONE_DATA_FIELD_HEADINGS: &[&str] = &[
    "internal gains",
    "solar gains",
    "operative temp",
    "internal air temp",
    "space heat demand",
    "space cool demand",
    "space heat demand unmet",
    "space cool demand unmet",
    "space heat demand unmet incremental",
    "space cool demand unmet incremental",
];

/// Contains the output timeseries for the heating and cooling systems, respectively.
#[derive(Debug, Deserialize, Serialize)]
pub struct OutputHeatingCoolingSystem {
    /// Heating system output, for each heating system (unit: kWh)
    pub heating_system_output: IndexMap<Option<ArcStr>, Vec<f64>>,
    /// Cooling system output, keyed by cooling system name (unit: kWh)
    pub cooling_system_output: IndexMap<Option<ArcStr>, Vec<f64>>,
}

/// Hot water systems data for every time step.
#[derive(Debug, Deserialize, Serialize)]
#[cfg_attr(test, derive(FieldCount))]
pub struct OutputHotWaterSystems {
    // NB: Field order is important as it affects the output files.
    // Each field's alias is the heading to use in the core output CSV.
    /// Hot water volume required from hot water source, for each hot water source (unit: litres)
    pub demand: IndexMap<ArcStr, Vec<f64>>,
    /// Hot water energy demand at hot water source, for each hot water source (unit: kWh)
    pub energy_demand_at_hot_water_source: IndexMap<ArcStr, Vec<f64>>,
    /// Hot water energy demand at connected tapping points, for each hot water source (unit: kWh)
    pub energy_demand_at_tapping_points: IndexMap<ArcStr, Vec<f64>>,
    /// Total hot water event duration, for each hot water source (unit: minutes)
    pub duration: IndexMap<ArcStr, Vec<f64>>,
    /// Number of hot water events, for each hot water source (unit: count)
    pub events_count: IndexMap<ArcStr, Vec<f64>>,
    /// Pipework losses, for each hot water source (unit: kWh)
    pub losses_pipework: IndexMap<ArcStr, Vec<f64>>,
    /// Primary pipework losses, for each hot water source (unit: kWh)
    pub losses_primary_pipework: IndexMap<ArcStr, Vec<f64>>,
    /// Storage losses, for each hot water source (unit: kWh)
    pub losses_storage: IndexMap<ArcStr, Vec<f64>>,
}

#[derive(Clone, Copy, Deserialize_enum_str, Debug, Eq, Hash, PartialEq, Serialize_enum_str)]
#[cfg_attr(test, derive(EnumCountMacro, EnumIter))]
pub(crate) enum OutputHotWaterSystemsAlias {
    #[serde(rename = "hot water volume required from hot water source")]
    VolumeRequired,
    #[serde(rename = "hot water energy demand at hot water source")]
    EnergyDemandSource,
    #[serde(rename = "hot water energy demand at connected tapping points")]
    EnergyDemandTappingPoints,
    #[serde(rename = "total event duration")]
    TotalEventDuration,
    #[serde(rename = "number of events")]
    NumberOfEvents,
    #[serde(rename = "distribution pipework losses")]
    DistributionPipeworkLosses,
    #[serde(rename = "primary pipework losses")]
    PrimaryPipeworkLosses,
    #[serde(rename = "storage losses")]
    StorageLosses,
}

impl OutputHotWaterSystems {
    pub(crate) fn fields(&self) -> [(OutputHotWaterSystemsAlias, Vec<ArcStr>); 8] {
        [
            (
                OutputHotWaterSystemsAlias::VolumeRequired,
                self.demand.keys().cloned().collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::EnergyDemandSource,
                self.energy_demand_at_hot_water_source
                    .keys()
                    .cloned()
                    .collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::EnergyDemandTappingPoints,
                self.energy_demand_at_tapping_points
                    .keys()
                    .cloned()
                    .collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::TotalEventDuration,
                self.duration.keys().cloned().collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::NumberOfEvents,
                self.events_count.keys().cloned().collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::DistributionPipeworkLosses,
                self.losses_pipework.keys().cloned().collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::PrimaryPipeworkLosses,
                self.losses_primary_pipework.keys().cloned().collect_vec(),
            ),
            (
                OutputHotWaterSystemsAlias::StorageLosses,
                self.losses_storage.keys().cloned().collect_vec(),
            ),
        ]
    }

    pub(crate) fn ordered_values(&self) -> [&IndexMap<ArcStr, Vec<f64>>; 8] {
        [
            &self.demand,
            &self.energy_demand_at_hot_water_source,
            &self.energy_demand_at_tapping_points,
            &self.duration,
            &self.events_count,
            &self.losses_pipework,
            &self.losses_primary_pipework,
            &self.losses_storage,
        ]
    }
}

/// Coefficients of performance for space heating & cooling, and hot water systems.
/// Null-values are used when a divide-by-zero occurs in the results. These are output as "DIV/0" in the CSVs.
#[derive(Debug, Deserialize, Serialize)]
pub struct OutputCop {
    /// Overall coefficient of performance for each heating system (unitless)
    pub space_heating_system: IndexMap<ArcStr, NumberOrDivisionByZero>,
    /// Overall coefficient of performance for each heating system (unitless)
    pub space_cooling_system: IndexMap<ArcStr, NumberOrDivisionByZero>,
    /// Overall coefficient of performance for each heating system (unitless)
    pub hot_water_system: IndexMap<ArcStr, NumberOrDivisionByZero>,
}

/// Emitters data for every time step.
#[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
pub struct OutputEmitters {
    /// Current time step
    pub simulation_time_idx: usize,
    /// Net energy output requested from the emitter (unit: kWh). May be
    /// negative (between zero and emitter minimum output) when the emitter
    /// is below room temperature and would cool the heated space below the
    /// heating setpoint if the emitter is not actively heated to reduce heat
    /// absorption from the heated space.
    pub energy_demand: f64,
    /// Required emitter temperature to satisfy zone setpoint (unit: Celsius)
    pub temp_emitter_required: f64,
    /// Time at which the emitter begins operating (unit: hours)
    pub time_heating_start: f64,
    /// Energy provided by heat source (unit: kWh)
    pub energy_provided_by_heat_source: f64,
    /// Temperature of the emitter (unit: Celsius)
    pub temp_emitter: StringOrNumber,
    /// Maximum temperature the emitter can safely reach (unit: Celsius)
    pub temp_emitter_max: f64,
    /// Energy released from emitters (unit: kWh)
    pub energy_released_from_emitters: f64,
    /// Desired supply temperature to the emitter (unit: Celsius)
    pub temp_flow_target: f64,
    /// Desired return temperature from the emitter (unit: Celsius)
    pub temp_return_target: f64,
    /// Whether the maximum emitter temperature is used as the final supply temperature
    pub temp_emitter_max_is_final_temp: bool,
    /// Energy required from the heat source (unit: kWh)
    pub energy_required_from_heat_source: f64,
    /// Fan electricity consumption (unit: kWh)
    #[serde(rename = "fan_energy_kWh")]
    pub fan_energy_kwh: f64,
}

/// The raw HEM Core outputs, from Corpus::run()
///
/// For the _unmet_demand energy supply object, end-uses are:
///   - space heating or cooling per zone, where the naming convention is _unmet_demand: [zone name from input]
///   - water heating unmet demand, where the naming convention is _unmet_demand: [hot water source names from input]
///
/// The per-zone end-use combines unmet heating and unmet cooling in one figure. The two are
/// reported separately as the space_heat_demand_unmet and space_cool_demand_unmet fields of
/// zone_data.
///
/// The _unmet_demand energy supply accumulates those per-timestep figures as they stand. A
/// shortfall that persists is recorded again in every timestep it lasts, so the accumulated
/// figure counts the same deficit repeatedly and grows as the simulation timestep shortens.
/// The space_heat_demand_unmet_incremental and space_cool_demand_unmet_incremental fields of
/// zone_data hold the same series with that repetition removed.
///
/// For all other energy supplies, end-use names refer to specific systems or appliances specified in the input file.
#[derive(Debug, Deserialize, Serialize)]
pub struct OutputCore {
    /// The list of timesteps, serves as an index for the other outputs (unit: Hours)
    pub timestep_array: Vec<f64>,
    /// Total energy (unit: kWh)
    pub results_totals: IndexMap<ArcStr, Vec<f64>>,
    /// Energy per supply, per end use (unit: kWh)
    pub results_end_user: IndexMap<ArcStr, IndexMap<ArcStr, Vec<f64>>>,
    /// Total energy imported from the grid, including both direct consumption and battery charging (unit: kWh)
    pub energy_import: IndexMap<ArcStr, Vec<f64>>,
    /// Total energy exported to the grid (unit: kWh)
    pub energy_export: IndexMap<ArcStr, Vec<f64>>,
    /// Energy imported from the grid directly to consumption. Does not include grid to battery charging (unit: kWh)
    pub grid_to_consumption: IndexMap<ArcStr, Vec<f64>>,
    /// On-site generation immediately exported to the grid (unit: kWh)
    pub generation_to_grid: IndexMap<ArcStr, Vec<f64>>,
    /// On-site generation immediately consumed within the dwelling. Does not include energy via storage or PV diverter (unit: kWh)
    pub energy_generated_consumed: IndexMap<ArcStr, Vec<f64>>,
    /// Energy from on-site generation to storage. Does not include energy from the grid to storage (unit: kWh)
    pub energy_to_storage: IndexMap<ArcStr, Vec<f64>>,
    /// Energy discharged from storage to consumption (unit: kWh)
    pub energy_from_storage: IndexMap<ArcStr, Vec<f64>>,
    /// Total energy exported from storage to grid (unit: kWh)
    pub storage_to_grid: IndexMap<ArcStr, Vec<f64>>,
    /// Energy imported from the grid to storage. Does not include energy from on-site generation to storage (unit: kWh)
    pub storage_from_grid: IndexMap<ArcStr, Vec<f64>>,
    /// Battery charge level (unit: ratio 0 to 1)
    pub battery_state_of_charge: IndexMap<ArcStr, Vec<f64>>,
    /// Surplus on-site generation diverted to PV diverter, e.g. immersion heater (unit: kWh)
    pub energy_diverted: IndexMap<ArcStr, Vec<f64>>,
    /// On-site generation curtailed because grid export reached the export power limit. Neither consumed, stored, diverted nor exported (unit: kWh)
    pub generation_curtailed: IndexMap<ArcStr, Vec<f64>>,
    /// Fraction of on-site generation immediately consumed within the dwelling. Does not include energy to storage or diverters (unit: ratio 0 to 1)
    pub beta_factor: IndexMap<ArcStr, Vec<f64>>,
    /// List of the unique zone names in the zone data
    pub zone_list: Vec<ArcStr>,
    pub zone_data: OutputZoneData,
    pub heating_cooling_system: OutputHeatingCoolingSystem,
    pub cop: OutputCop,
    /// Ventilation ductwork gains (unit: W)
    pub ductwork_gains: Vec<f64>,
    /// Heat balance data for each zone.
    pub heat_balance_all: OutputHeatBalanceAll,
    /// Heat source wet detailed results.
    pub heat_source_wet_results: IndexMap<ArcStr, ResultsPerTimestep>,
    /// Annual heat source wet detailed results.
    pub heat_source_wet_results_annual: IndexMap<ArcStr, ResultsAnnual>,
    /// Hot water source results.
    /// Currently unstructured, see CSV for column-order.
    pub hot_water_source_results: IndexMap<ArcStr, Vec<Vec<StringOrNumber>>>,
    /// Heating system emitters detailed outputs.
    /// Currently unstructured, see CSV for column-order.
    pub emitters: IndexMap<ArcStr, IndexMap<usize, OutputEmitters>>,
    /// Electric storage heaters detailed outputs.
    /// Currently unstructured, see CSV for column-order.
    pub electric_storage_heaters: IndexMap<ArcStr, IndexMap<usize, Vec<f64>>>,
    /// Ventilation detailed outputs.
    /// Currently unstructured, see CSV for column-order.
    pub ventilation: Vec<Vec<StringOrNumber>>,
    pub hot_water_systems: OutputHotWaterSystems,
}

pub(crate) type OutputHeatBalanceAll =
    IndexMap<ArcStr, IndexMap<ArcStr, IndexMap<ArcStr, Vec<f64>>>>;

/// Details of the time-step with the peak electricity consumption within the simulation.
#[derive(Debug, Deserialize, Serialize)]
pub struct OutputSummaryPeakElectricityConsumption {
    /// The maximum electricity consumption (unit: kWh)
    pub peak: f64,
    /// The time step the peak occurred at
    pub index: usize,
    /// The month the peak occurred in (1=January, 12=December)
    pub month: u8,
    /// The day of the month the peak occurred on
    pub day: u8,
    /// The hour of the day the peak occurred on. Decimal-time is used if the simulation step is less than 1 hour.
    pub hour: f64,
}

#[derive(Debug, Deserialize, Serialize)]
#[cfg_attr(test, derive(FieldCount))]
pub struct OutputSummaryEnergySupply {
    /// All energy generated on site (unit: kWh)
    pub generation: f64,
    /// All energy consumed for space and water heating, appliances and cooking (unit: kWh)
    pub consumption: f64,
    /// Total on-site generation immediately consumed within the dwelling. Does not include energy via storage or PV diverter (unit: kWh)
    pub generation_to_consumption: f64,
    /// Total on-site generation immediately exported to the grid (unit: kWh)
    pub generation_to_grid: f64,
    /// Total surplus on-site generation diverted to PV diverter, e.g. immersion heater (unit: kWh)
    pub generation_to_diverter: f64,
    /// Total on-site generation curtailed because grid export reached the export power limit. Neither consumed, stored, diverted nor exported (unit: kWh)
    pub generation_curtailed: f64,
    /// Total energy imported from the grid directly to consumption. Does not include grid to battery charging (unit: kWh)
    pub grid_to_consumption: f64,
    /// Total energy imported from the grid to storage. Does not include on-site generation to storage (unit: kWh)
    pub grid_to_storage: f64,
    /// Total energy exported from storage to grid (unit: kWh)
    pub storage_to_grid: f64,
    /// Total on-site generation put into storage. Does not include energy from the grid to storage (unit: kWh)
    pub generation_to_storage: f64,
    /// Total energy discharged from storage to consumption (unit: kWh)
    pub storage_to_consumption: f64,
    /// Storage round-trip efficiency: total energy discharged from storage divided by total energy put into storage from both grid and on-site generation (unit: ratio)
    pub storage_efficiency: Option<f64>,
    /// Net import: total gross import minus total gross export (unit: kWh)
    pub net_import: f64,
    /// Total energy imported from the grid, including both direct consumption and battery charging (unit: kWh)
    pub total_gross_import: f64,
    /// Total energy exported to the grid (unit: kWh)
    pub total_gross_export: f64,
}

impl OutputSummaryEnergySupply {
    pub(crate) fn field(&self, key: &EnergySupplyStatKey) -> Option<f64> {
        match key {
            EnergySupplyStatKey::Generation => self.generation.into(),
            EnergySupplyStatKey::Consumption => self.consumption.into(),
            EnergySupplyStatKey::GenerationToConsumption => self.generation_to_consumption.into(),
            EnergySupplyStatKey::GridToConsumption => self.grid_to_consumption.into(),
            EnergySupplyStatKey::TotalGrossImport => self.total_gross_import.into(),
            EnergySupplyStatKey::TotalGrossExport => self.total_gross_export.into(),
            EnergySupplyStatKey::GenerationToGrid => self.generation_to_grid.into(),
            EnergySupplyStatKey::NetImport => self.net_import.into(),
            EnergySupplyStatKey::GenerationToStorage => self.generation_to_storage.into(),
            EnergySupplyStatKey::StorageToConsumption => self.storage_to_consumption.into(),
            EnergySupplyStatKey::StorageFromGrid => self.grid_to_storage.into(),
            EnergySupplyStatKey::GenerationToDiverter => self.generation_to_diverter.into(),
            EnergySupplyStatKey::StorageEfficiency => self.storage_efficiency,
            EnergySupplyStatKey::GenerationCurtailed => self.generation_curtailed.into(),
            EnergySupplyStatKey::StorageToGrid => self.storage_to_grid.into(),
        }
    }
}

/// Summary outputs from HEM Core.
#[derive(Debug, Deserialize, Serialize)]
pub struct OutputSummary {
    /// Total floor-area of all zones (unit: m²)
    pub total_floor_area: f64,
    /// Space heating demand total (unit: kWh)
    pub space_heat_demand_total: f64,
    /// Space cooling demand total, as a negative value (unit: kWh)
    pub space_cool_demand_total: f64,
    /// Unmet space heating demand counted only where it rises between timesteps, total. A lower
    /// bound on the energy needed to hold the heating setpoint (unit: kWh)
    pub space_heat_demand_unmet_incremental_total: f64,
    /// Unmet space cooling demand counted only where it rises between timesteps, total, as a
    /// positive magnitude. A lower bound on the energy needed to hold the cooling setpoint
    /// (unit: kWh)
    pub space_cool_demand_unmet_incremental_total: f64,
    pub electricity_peak_consumption: OutputSummaryPeakElectricityConsumption,
    pub energy_supply: IndexMap<ArcStr, OutputSummaryEnergySupply>,
    /// Delivered energy summary, total energy per fuel and end-use (unit: kWh)
    pub delivered_energy: IndexMap<ArcStr, IndexMap<ArcStr, f64>>,
    /// 75th percentile of hot water demand summed over each 24 hour segment of the simulation (unit: litres)
    pub hot_water_demand_daily_75th_percentile: IndexMap<ArcStr, f64>,
}

impl OutputSummary {
    /// Space heating demand total per floor-area (unit: kWh/m²)
    pub(crate) fn space_heat_demand_by_floor_area(&self) -> f64 {
        self.space_heat_demand_total / self.total_floor_area
    }

    /// Space cooling demand total per floor-area, as a negative value (unit: kWh/m²)
    pub(crate) fn space_cool_demand_by_floor_area(&self) -> f64 {
        self.space_cool_demand_total / self.total_floor_area
    }

    /// Unmet space heating demand counted only where it rises between timesteps, per floor-area.
    /// A lower bound on the energy needed to hold the heating setpoint (unit: kWh/m²)
    pub(crate) fn space_heat_demand_unmet_incremental_total_by_floor_area(&self) -> f64 {
        self.space_heat_demand_unmet_incremental_total / self.total_floor_area
    }

    /// Unmet space cooling demand counted only where it rises between timesteps, per floor-area,
    /// as a positive magnitude. A lower bound on the energy needed to hold the cooling setpoint
    /// (unit: kWh/m²)
    pub(crate) fn space_cool_demand_unmet_incremental_total_by_floor_area(&self) -> f64 {
        self.space_cool_demand_unmet_incremental_total / self.total_floor_area
    }

    pub(crate) fn delivered_energy_by_floor_area(&self) -> IndexMap<ArcStr, IndexMap<ArcStr, f64>> {
        self.delivered_energy
            .iter()
            .map(|(fuel, end_use_map)| {
                (
                    fuel.clone(),
                    end_use_map
                        .iter()
                        .map(|(end_use, energy)| (end_use.clone(), energy / self.total_floor_area))
                        .collect(),
                )
            })
            .collect()
    }

    pub fn delivered_energy(&self) -> &IndexMap<ArcStr, IndexMap<ArcStr, f64>> {
        &self.delivered_energy
    }
}

#[derive(Debug, Deserialize, Serialize)]
pub struct OutputMetadata {
    pub(crate) hem_core_version: Cow<'static, str>, // deserialization doesn't like the static lifetime, so using a cow here
}

#[derive(Debug, Deserialize, Serialize)]
pub struct Output {
    #[serde(rename = "static")]
    pub static_: OutputStatic,
    pub core: OutputCore,
    pub summary: OutputSummary,
    pub metadata: OutputMetadata,
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use rstest::*;

    #[rstest]
    fn test_output_summary_computed_fields() {
        let mut base_summary = OutputSummary {
            total_floor_area: 0.0,
            space_heat_demand_total: 0.0,
            space_cool_demand_total: 0.0,
            space_heat_demand_unmet_incremental_total: 0.0,
            space_cool_demand_unmet_incremental_total: 0.0,
            electricity_peak_consumption: OutputSummaryPeakElectricityConsumption {
                peak: 0.0,
                index: 0,
                month: 0,
                day: 0,
                hour: 0.0,
            },
            energy_supply: Default::default(),
            delivered_energy: Default::default(),
            hot_water_demand_daily_75th_percentile: Default::default(),
        };

        let space_heat_demand_data = [
            (100.0, 12_000.0, 120.0),
            (50.0, 12_000.0, 240.0),
            (85.0, 12_000.0, 141.1764705882),
        ];

        for (total_floor_area, space_heat_demand_total, expected) in space_heat_demand_data {
            base_summary.total_floor_area = total_floor_area;
            base_summary.space_heat_demand_total = space_heat_demand_total;
            assert_relative_eq!(
                base_summary.space_heat_demand_by_floor_area(),
                expected,
                epsilon = 1e-7
            );
        }

        let space_cool_demand_data = [
            (100.0, 6_000.0, 60.0),
            (50.0, 6_000.0, 120.0),
            (85.0, 2_000.0, 23.529411764705),
        ];

        for (total_floor_area, space_cool_demand_total, expected) in space_cool_demand_data {
            base_summary.total_floor_area = total_floor_area;
            base_summary.space_cool_demand_total = space_cool_demand_total;
            assert_relative_eq!(
                base_summary.space_cool_demand_by_floor_area(),
                expected,
                epsilon = 1e-7
            );
        }

        let space_heat_demand_unmet_incremental_data = [(100.0, 90.0, 0.9)];

        for (total_floor_area, space_heat_demand_unmet_incremental_total, expected) in
            space_heat_demand_unmet_incremental_data
        {
            base_summary.total_floor_area = total_floor_area;
            base_summary.space_heat_demand_unmet_incremental_total =
                space_heat_demand_unmet_incremental_total;
            assert_relative_eq!(
                base_summary.space_heat_demand_unmet_incremental_total_by_floor_area(),
                expected,
                epsilon = 1e-7
            );
        }

        let space_cool_demand_unmet_incremental_data = [(50.0, 15.0, 0.3)];

        for (total_floor_area, space_cool_demand_unmet_incremental_total, expected) in
            space_cool_demand_unmet_incremental_data
        {
            base_summary.total_floor_area = total_floor_area;
            base_summary.space_cool_demand_unmet_incremental_total =
                space_cool_demand_unmet_incremental_total;
            assert_relative_eq!(
                base_summary.space_cool_demand_unmet_incremental_total_by_floor_area(),
                expected,
                epsilon = 1e-7
            );
        }

        #[allow(clippy::type_complexity)]
        let delivered_energy_data: [(
            f64,
            IndexMap<ArcStr, IndexMap<ArcStr, f64>>,
            IndexMap<ArcStr, IndexMap<ArcStr, f64>>,
        ); 1] = [(
            100.0,
            IndexMap::from([
                (
                    "total".into(),
                    IndexMap::from([
                        ("total".into(), 20_000.0),
                        ("_unmet_demand".into(), 0.0),
                        ("cooking".into(), 3_000.0),
                        ("lighting".into(), 500.0),
                    ]),
                ),
                (
                    "mains_elec".into(),
                    IndexMap::from([
                        ("total".into(), 20_000.0),
                        ("_unmet_demand".into(), 0.0),
                        ("cooking".into(), 1_000.0),
                        ("lighting".into(), 500.0),
                    ]),
                ),
            ]),
            IndexMap::from([
                (
                    "total".into(),
                    IndexMap::from([
                        ("total".into(), 200.0),
                        ("_unmet_demand".into(), 0.0),
                        ("cooking".into(), 30.0),
                        ("lighting".into(), 5.0),
                    ]),
                ),
                (
                    "mains_elec".into(),
                    IndexMap::from([
                        ("total".into(), 200.0),
                        ("_unmet_demand".into(), 0.0),
                        ("cooking".into(), 10.0),
                        ("lighting".into(), 5.0),
                    ]),
                ),
            ]),
        )];

        for (total_floor_area, delivered_energy, expected) in delivered_energy_data {
            base_summary.total_floor_area = total_floor_area;
            base_summary.delivered_energy = delivered_energy;
            assert_eq!(base_summary.delivered_energy_by_floor_area(), expected);
        }
    }

    mod check_collection_methods_reflect_all_fields {
        use super::*;
        use field_count::FieldCount;
        use strum::IntoEnumIterator;

        /// a set of checks that methods on structs that return e.g. all the fields of a struct
        /// actually always return the all the fields (by count)

        #[test]
        fn test_output_zone_data_all_fields_have_correct_count() {
            let fields = OutputZoneData::field_count();

            let zone = arcstr::literal!("zone");

            let data = OutputZoneData {
                internal_gains: [(zone.clone(), Default::default())].into(),
                solar_gains: [(zone.clone(), Default::default())].into(),
                operative_temp: [(zone.clone(), Default::default())].into(),
                internal_air_temp: [(zone.clone(), Default::default())].into(),
                space_heat_demand: [(zone.clone(), Default::default())].into(),
                space_cool_demand: [(zone.clone(), Default::default())].into(),
                space_heat_demand_unmet: [(zone.clone(), Default::default())].into(),
                space_cool_demand_unmet: [(zone.clone(), Default::default())].into(),
                space_heat_demand_unmet_incremental: [(zone.clone(), Default::default())].into(),
                space_cool_demand_unmet_incremental: [(zone.clone(), Default::default())].into(),
            };
            assert_eq!(fields, data.ordered_values_for_zone(&zone).len());
            assert_eq!(fields, OUTPUT_ZONE_DATA_FIELD_HEADINGS.len());
        }

        #[test]
        fn test_key_for_every_energy_supply_stat() {
            assert_eq!(
                EnergySupplyStatKey::iter().count(),
                OutputSummaryEnergySupply::field_count()
            );
        }

        #[test]
        fn test_hot_water_system_aliases_align_to_field_counts() {
            assert_eq!(
                OutputHotWaterSystemsAlias::iter().count(),
                OutputHotWaterSystems::field_count()
            );
        }
    }
}
