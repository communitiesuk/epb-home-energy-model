use crate::compare_floats::{max_of_2, min_of_2};
use crate::core::external_conditions::ExternalConditions;
use crate::core::simulation_time::Timestep;
use crate::input::BatteryLocation;
use crate::input::ElectricBattery as ElectricBatteryInput;
use crate::warnings::{maybe_warning, ResultWithWarning};
use approx::relative_eq;
use atomic_float::AtomicF64;
use std::convert::Infallible;
use std::sync::atomic::Ordering;
use std::sync::Arc;

// Below this fraction of original capacity, the battery can only store or deliver
// a negligible amount of energy (state of health reaches exactly 0 at battery_age
// 25). Warning below this threshold, rather than only
// at exactly 0, catches both a mistyped battery_age (e.g. 25 instead of 2.5) and a
// battery that is close enough to end of life to be functionally inert.
// 10% SoH is an arbitrary threshold, mapping to a battery age of 22.5
const STATE_OF_HEALTH_LOW_WARNING_THRESHOLD: f64 = 0.1;

/// An object to represent an electric battery system
#[derive(Debug)]
pub struct ElectricBattery {
    /// the maximum capacity of the battery
    _capacity: f64,
    /// charge/discharge round trip efficiency of battery system (between 0 & 1)
    charge_discharge_efficiency: f64,
    minimum_charge_rate: f64,
    maximum_charge_rate: f64,
    maximum_discharge_rate: f64,
    battery_location: BatteryLocation,
    grid_charging_possible: bool,
    grid_exporting_possible: bool,
    simulation_timestep: f64,
    external_conditions: Arc<ExternalConditions>,
    /// the current energy stored in the battery at the
    /// end of hour (kWh)
    current_energy_stored: AtomicF64,
    total_time_charging_current_timestep: AtomicF64,
    state_of_health: f64,
    max_capacity: f64,
    one_way_battery_efficiency: f64,
}

/// Arguments:
/// * `capacity` - the maximum capacity of the battery (kWh)
/// * `charge_discharge_efficiency` - charge/discharge round trip efficiency of battery
///                                       system (between 0 & 1)
/// * `battery_age` - the starting age of the battery in (years)
/// * `minimum_charge_rate` - the minimum charge rate one way trip the battery allows (kW)
/// * `maximum_charge_rate` - the maximum charge rate one way trip the battery allows (kW)
/// * `maximum_discharge_rate` - the maximum discharge rate one way trip the battery allows (kW)
/// * `battery_location` - Location of battery (outside or inside)
/// * `grid_charging_possible` - Is charging from the grid possible?
/// * `grid_exporting_possible` - Is exporting to grid possible?
/// * `simulation_timestep` - timestep of the simulation time
/// * `external_conditions` - reference to ExternalConditions object
impl ElectricBattery {
    pub fn new(
        capacity: f64,
        charge_discharge_efficiency: f64,
        battery_age: f64,
        minimum_charge_rate: f64,
        maximum_charge_rate: f64,
        maximum_discharge_rate: f64,
        battery_location: BatteryLocation,
        grid_charging_possible: bool,
        grid_exporting_possible: bool,
        simulation_timestep: f64,
        external_conditions: Arc<ExternalConditions>,
    ) -> ResultWithWarning<Self, Infallible, String> {
        let state_of_health = Self::state_of_health_equ(battery_age).max(0.);

        let warning: Option<String> = (state_of_health < STATE_OF_HEALTH_LOW_WARNING_THRESHOLD).then(
            || format!(
                "Battery state of health is {:.1} at battery_age {battery_age} years. It can store and deliver very little or no energy for the rest of the simulation. Check that battery_age is correct.",
                state_of_health * 100.,
            )
        );

        // below code, in combination with charge_discharge_efficiency minimum value being 0, is
        // erroneous and leads to NaN error further on (upstream python throws a ZeroDivisionError
        // immediately), reported upstream
        let one_way_battery_efficiency = charge_discharge_efficiency.powf(0.5);

        let elec_battery = Self {
            _capacity: capacity,
            charge_discharge_efficiency,
            minimum_charge_rate,
            maximum_charge_rate,
            maximum_discharge_rate,
            battery_location,
            grid_charging_possible,
            grid_exporting_possible,
            simulation_timestep,
            external_conditions,
            current_energy_stored: Default::default(),
            total_time_charging_current_timestep: Default::default(),
            state_of_health,
            // Calculate max capacity based on battery original capacity * state of health
            max_capacity: capacity * state_of_health,
            one_way_battery_efficiency,
        };

        maybe_warning(elec_battery, warning)
    }

    pub fn from_input(
        input: &ElectricBatteryInput,
        simulation_timestep: f64,
        external_conditions: Arc<ExternalConditions>,
    ) -> ResultWithWarning<Self, Infallible, String> {
        let ElectricBatteryInput {
            capacity,
            charge_discharge_efficiency_round_trip,
            battery_age,
            minimum_charge_rate_one_way_trip,
            maximum_charge_rate_one_way_trip,
            maximum_discharge_rate_one_way_trip,
            battery_location,
            grid_charging_possible,
            grid_exporting_possible,
            ..
        } = input;
        Self::new(
            *capacity,
            *charge_discharge_efficiency_round_trip,
            *battery_age,
            *minimum_charge_rate_one_way_trip,
            *maximum_charge_rate_one_way_trip,
            *maximum_discharge_rate_one_way_trip,
            *battery_location,
            *grid_charging_possible,
            *grid_exporting_possible,
            simulation_timestep,
            external_conditions,
        )
    }

    /// Equation for charge rate as function of state of charge (used for calculating the maximum charge rate)
    /// We included this as a function in anticipation to the dependency between the charge/discharge rate with the
    /// state of charge. Having considered the evidence available, we don't think we have solid enough basis to
    /// propose an equation to model this dependency yet.
    /// TODO (from Python) Revisit available research to improve charge/discharge rate dependency with state of charge
    ///      Consider paper "Joint State of Charge (SOC) and State of Health (SOH) Estimation for Lithium-Ion Batteries
    ///      Packs of Electric Vehicles. Principal Author: Panpan Hu
    fn charge_rate_soc_equ(_state_of_charge: f64) -> f64 {
        1.
    }

    /// Equation for discharge rate as function of state of charge (used for calculating the maximum discharge rate)
    /// We included this as a function in anticipation to the dependency between the charge/discharge rate with the
    /// state of charge. Having considered the evidence available, we don't think we have solid enough basis to
    /// propose an equation to model this dependency yet.
    /// TODO (from Python) Revisit available research to improve charge/discharge rate dependency with state of charge
    ///      Consider paper "Joint State of Charge (SOC) and State of Health (SOH) Estimation for Lithium-Ion Batteries
    ///      Packs of Electric Vehicles. Principal Author: Panpan Hu
    fn discharge_rate_soc_equ(_state_of_charge: f64) -> f64 {
        1.
    }

    /// Equation for battery capacity as function of external air temperature (only used if battery is outside)
    /// Based on manufacturer data (graph): https://www.bonnenbatteries.com/the-effect-of-low-temperature-on-lithium-batteries/
    /// TODO (from Python) Revisit available research to improve capacity temperature dependency
    #[allow(clippy::unreadable_literal)]
    fn capacity_temp_equ(air_temp: f64) -> f64 {
        if air_temp > 20. {
            1.
        } else {
            0.8496 + 0.01208 * air_temp - 0.000228 * air_temp.powi(2)
        }
    }

    /// Equation for battery state of health as function of battery age
    /// Based on manufacturer guarantee of 60% remaining capacity after 10 years - i.e. 4% drop per year.
    /// The data is discharge capacity, so the factor limits how much stored energy can be
    /// discharged (see __energy_stored_inaccessible); it does not affect efficiency.
    /// Guaranteed performance is probably quite conservative. Seek to refine this in future.
    /// TODO (from Python) Seek less conservative source
    fn state_of_health_equ(battery_age: f64) -> f64 {
        -0.04 * battery_age + 1.
    }

    pub(crate) fn get_charge_efficiency(&self) -> f64 {
        self.one_way_battery_efficiency
    }

    /// Return the discharge efficiency of the battery.
    /// The fraction of internal energy that becomes useful terminal output.
    pub(crate) fn get_discharge_efficiency(&self) -> f64 {
        self.one_way_battery_efficiency
    }

    pub(crate) fn is_grid_exporting_possible(&self) -> bool {
        self.grid_exporting_possible
    }

    pub(crate) fn is_grid_charging_possible(&self) -> bool {
        self.grid_charging_possible
    }

    /// Whether the battery can currently store or deliver any energy.
    ///
    /// A battery whose age has driven state of health to zero (e.g. a very old
    /// battery_age) has no usable capacity: it cannot charge, discharge, import
    /// from or export to grid. Callers should skip battery interactions entirely
    /// via this check rather than dividing by a zero efficiency or zero capacity.
    pub(crate) fn has_usable_capacity(&self) -> bool {
        !relative_eq!(self.state_of_health, 0.0, epsilon = 1e-10)
    }

    /// A fully degraded battery has zero max capacity, making state of charge
    /// mathematically undefined (0/0). Physically it holds no charge, so report
    /// 0 rather than dividing by zero.
    pub(crate) fn get_state_of_charge(&self) -> f64 {
        if !self.has_usable_capacity() {
            return 0.0;
        }

        self.current_energy_stored.load(Ordering::SeqCst) / self.max_capacity
    }

    pub(crate) fn get_max_capacity(&self) -> f64 {
        self.max_capacity
    }

    /// Return the stored energy that can currently be discharged, in kWh.
    ///
    /// Cold makes the bottom share of capacity inaccessible to discharge (see
    /// energy_stored_inaccessible), so only the energy stored above that floor can be
    /// delivered at the current temperature.
    pub(crate) fn get_energy_stored_accessible(&self, timestep: Timestep) -> f64 {
        0.0f64.max(
            self.current_energy_stored.load(Ordering::SeqCst)
                - self.energy_stored_inaccessible(timestep),
        )
    }

    /// Arguments:
    /// * `energy_flow` - the supply (-ve) or demand (+ve) to/on the electric battery (kWh)
    /// * `charging_from_grid` - True when the battery is charging from the grid in this
    ///                          timestep; the minimum charge rate is then not applied,
    ///                          whether the charge comes from the grid or from on-site
    ///                          generation.
    ///
    /// Other variables:
    /// * `energy_available_to_charge_battery` - the total energy that could charge/discharge the battery
    ///                                          including losses from charging efficiency (kWh)
    /// * `current_energy_stored_unconstrained` - current energy stored in battery + the total energy that
    ///                                           would charge/discharge the battery without minimum/maximum
    ///                                           constraints of the battery (kWh)
    /// * `energy_accepted_by_battery` - the total energy the battery is able to supply or charge (kWh)
    pub(crate) fn charge_discharge_battery(
        &self,
        energy_flow: f64,
        charging_from_grid: Option<bool>,
        simtime: Timestep,
    ) -> f64 {
        let charging_from_grid = charging_from_grid.unwrap_or(false);

        let timestep = self.simulation_timestep;
        let total_time_charging_current_timestep = self
            .total_time_charging_current_timestep
            .load(Ordering::SeqCst);

        if (timestep < total_time_charging_current_timestep
            || relative_eq!(
                timestep,
                total_time_charging_current_timestep,
                max_relative = 1e-09
            ))
            && energy_flow < 0.
        {
            // No more scope for charging
            return 0.;
        }

        // A fully degraded battery cannot store or deliver any energy, and its state of
        // charge is undefined, so exit before using it.
        if !self.has_usable_capacity() {
            return 0.;
        }

        let mut max_charge_rate: Option<f64> = None;

        // Calculate State of Charge (SoC)
        let state_of_charge = Self::get_state_of_charge(self);

        // Ensure state_of_charge is between 0 and 1
        let state_of_charge = min_of_2(state_of_charge, 1.);
        let state_of_charge = max_of_2(state_of_charge, 0.);

        // Convert energy_flow (in kWh) to a power (in kW) by dividing energy by timestep (in hours)
        let energy_available_to_charge_battery = if energy_flow < 0. {
            // Charging battery
            // Convert energy_flow (in kWh) to a power (in kW) by dividing energy by time available for charging (in hours)
            let energy_flow_power = energy_flow
                / (timestep
                    - self
                        .total_time_charging_current_timestep
                        .load(Ordering::SeqCst));
            // If supply is less than minimum charge rate, do not add charge to the battery
            if !charging_from_grid && -energy_flow_power < self.minimum_charge_rate {
                0.
            } else {
                let (max_charge, max_charge_rate_temp) = self.calculate_max_charge(state_of_charge);
                max_charge_rate = max_charge_rate_temp;
                (-energy_flow * self.one_way_battery_efficiency).min(max_charge)
            }
        } else {
            // Discharging battery
            let max_discharge = if charging_from_grid {
                0.
            } else {
                // max charge energy the battery can supply in the timestep
                self.calculate_max_discharge(state_of_charge)
            };

            // Internal energy depleted = terminal demand / discharge efficiency
            (-energy_flow).max(max_discharge) / self.one_way_battery_efficiency
        };

        // Charge/discharge the battery by the amount available
        let current_energy_stored_unconstrained =
            self.current_energy_stored.load(Ordering::SeqCst) + energy_available_to_charge_battery;

        let prev_energy_stored = self.current_energy_stored.load(Ordering::SeqCst);
        // Energy stored cannot exceed battery capacity, and discharge cannot reach the energy
        // made inaccessible by cold. If cold has made more inaccessible than is stored,
        // discharge stops at the current level, rather than the floor raising the level to the
        // energy made inaccessible.
        let energy_stored_min = prev_energy_stored.min(self.energy_stored_inaccessible(simtime));
        self.current_energy_stored.store(
            self.max_capacity
                .min(energy_stored_min.max(current_energy_stored_unconstrained)),
            Ordering::SeqCst,
        );
        let energy_accepted_by_battery =
            self.current_energy_stored.load(Ordering::SeqCst) - prev_energy_stored;

        // Return the supply/demand energy the battery can accept (including charging/discharging losses)
        if energy_flow < 0. {
            // Charging battery
            // Calculate charging time of battery
            let time_charging_current_load = match max_charge_rate {
                Some(max_charge_rate) if max_charge_rate >= 0. => {
                    (energy_accepted_by_battery / max_charge_rate / self.one_way_battery_efficiency)
                        .min(
                            timestep
                                - self
                                    .total_time_charging_current_timestep
                                    .load(Ordering::SeqCst),
                        )
                }
                _ => 0.,
            };

            self.total_time_charging_current_timestep
                .fetch_add(time_charging_current_load, Ordering::SeqCst);

            // Convert internal energy to the energy drawn from the supply (which may be the
            // grid or on-site generation)
            -energy_accepted_by_battery / self.one_way_battery_efficiency
        } else {
            // Discharging battery
            // Convert internal energy released to terminal energy delivered
            -energy_accepted_by_battery * self.one_way_battery_efficiency
        }
    }

    /// Return the stored energy that cannot currently be discharged because of temperature.
    ///
    /// Cold reduces a battery's discharge capacity: its internal resistance rises, so its
    /// voltage reaches the cut-off while energy is still stored. That energy is not lost; it
    /// can be discharged once the battery warms. It is modelled as the bottom
    /// (1 - temperature factor) share of the battery's capacity. Charging is not limited.
    fn energy_stored_inaccessible(&self, timestep: Timestep) -> f64 {
        (1.0 - self.limit_capacity_due_to_temp(timestep)) * self.max_capacity
    }

    fn limit_capacity_due_to_temp(&self, simtime: Timestep) -> f64 {
        let air_temp = match self.battery_location {
            BatteryLocation::Outside => self.external_conditions.air_temp(simtime),
            BatteryLocation::Inside => 20., // Fixed for now, but if we add zone location of battery (if inside) as an input, we could look this up in future.
        };

        max_of_2(0., min_of_2(1., Self::capacity_temp_equ(air_temp)))
    }

    /// Calculate the maximum rate of charge rate based on the current state of charge of the battery
    /// Arguments:
    /// * `state_of_charge` - the current state of charge (0 - 1) of the battery
    fn calculate_max_charge(&self, state_of_charge: f64) -> (f64, Option<f64>) {
        let charge_factor_for_soc = Self::charge_rate_soc_equ(state_of_charge);
        let max_charge_rate = self.maximum_charge_rate * charge_factor_for_soc;
        let max_charge =
            self.maximum_charge_rate * charge_factor_for_soc * self.simulation_timestep;

        (max_charge, Some(max_charge_rate))
    }

    /// Calculate the maximum amount of discharge possible based on the current state of charge of the battery
    /// Arguments:
    /// * `state_of_charge` - the current state of charge (0 - 1) of the battery
    pub(crate) fn calculate_max_discharge(&self, state_of_charge: f64) -> f64 {
        let discharge_factor_for_soc = Self::discharge_rate_soc_equ(state_of_charge);

        -(self.maximum_discharge_rate * discharge_factor_for_soc * self.simulation_timestep)
    }

    /// Calculations to be done at the end of each timestep
    pub(crate) fn timestep_end(&self) {
        // variables below need to be reset at the end of each timestep
        self.total_time_charging_current_timestep
            .store(Default::default(), Ordering::SeqCst);
    }

    pub(crate) fn get_charge_discharge_efficiency(&self) -> f64 {
        self.charge_discharge_efficiency
    }

    #[cfg(test)]
    pub(crate) fn get_total_time_charging_current_timestep(&self) -> f64 {
        self.total_time_charging_current_timestep
            .load(Ordering::SeqCst)
    }

    #[cfg(test)]
    pub(crate) fn set_total_time_charging_current_timestep(&self, time: f64) {
        self.total_time_charging_current_timestep
            .store(time, Ordering::SeqCst)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::external_conditions::{
        DaylightSavingsConfig, ShadingObject, ShadingObjectType, ShadingSegment,
    };
    use crate::core::simulation_time::SimulationTime;
    use crate::core::units::Orientation360;
    use approx::assert_relative_eq;
    use rstest::*;

    #[fixture]
    fn simulation_time() -> SimulationTime {
        SimulationTime::new(0., 8., 1.)
    }

    #[fixture]
    fn external_conditions(simulation_time: SimulationTime) -> ExternalConditions {
        ExternalConditions::new(
            &simulation_time.iter(),
            vec![0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 20.0],
            vec![3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1],
            vec![0., 20., 40., 60., 0., 20., 40., 60.]
                .into_iter()
                .map(Into::into)
                .collect(),
            vec![11., 25., 42., 52., 60., 44., 28., 15.],
            vec![11., 25., 42., 52., 60., 44., 28., 15.],
            vec![0.2; 8],
            51.42,
            -0.75,
            0,
            0,
            Some(0),
            1.,
            Some(1),
            Some(DaylightSavingsConfig::NotApplicable),
            false,
            false,
            vec![
                ShadingSegment {
                    start360: Orientation360::create_from_180(180.).unwrap(),
                    end360: Orientation360::create_from_180(135.).unwrap(),
                    ..Default::default()
                },
                ShadingSegment {
                    start360: Orientation360::create_from_180(135.).unwrap(),
                    end360: Orientation360::create_from_180(90.).unwrap(),
                    shading_objects: vec![ShadingObject {
                        object_type: ShadingObjectType::Overhang,
                        height: 2.2,
                        distance: 6.,
                    }],
                },
                ShadingSegment {
                    start360: Orientation360::create_from_180(90.).unwrap(),
                    end360: Orientation360::create_from_180(45.).unwrap(),
                    ..Default::default()
                },
                ShadingSegment {
                    start360: Orientation360::create_from_180(45.).unwrap(),
                    end360: Orientation360::create_from_180(0.).unwrap(),
                    shading_objects: vec![
                        ShadingObject {
                            object_type: ShadingObjectType::Obstacle,
                            height: 40.,
                            distance: 4.,
                        },
                        ShadingObject {
                            object_type: ShadingObjectType::Overhang,
                            height: 3.,
                            distance: 7.,
                        },
                    ],
                },
                ShadingSegment {
                    start360: Orientation360::create_from_180(0.).unwrap(),
                    end360: Orientation360::create_from_180(-45.).unwrap(),
                    shading_objects: vec![ShadingObject {
                        object_type: ShadingObjectType::Obstacle,
                        height: 3.,
                        distance: 8.,
                    }],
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
            .into(),
            None,
        )
        .unwrap()
    }

    #[fixture]
    fn electric_battery() -> ElectricBattery {
        electric_battery_result().unwrap()
    }

    #[fixture]
    fn electric_battery_result() -> ResultWithWarning<ElectricBattery, Infallible, String> {
        create_battery_with_age(3.)
    }

    fn create_battery_with_age(
        battery_age: f64,
    ) -> ResultWithWarning<ElectricBattery, Infallible, String> {
        let simulation_time = simulation_time();
        let external_conditions = external_conditions(simulation_time);

        ElectricBattery::new(
            2.,
            0.8,
            battery_age,
            0.001,
            1.5,
            1.5,
            BatteryLocation::Outside,
            false,
            false,
            simulation_time.step,
            Arc::new(external_conditions),
        )
    }

    #[rstest]
    fn test_get_charge_efficiency(electric_battery: ElectricBattery) {
        // One-way efficiency 0.8 ** 0.5
        assert_relative_eq!(electric_battery.get_charge_efficiency(), 0.8944271909999159);
    }

    #[rstest]
    fn test_get_discharge_efficiency(electric_battery: ElectricBattery) {
        // One-way efficiency 0.8 ** 0.5
        assert_relative_eq!(
            electric_battery.get_discharge_efficiency(),
            0.8944271909999159
        );
    }

    #[rstest]
    fn test_get_charge_discharge_efficiency(electric_battery: ElectricBattery) {
        assert_relative_eq!(electric_battery.get_charge_discharge_efficiency(), 0.8);
    }

    #[rstest]
    fn test_get_max_capacity(electric_battery: ElectricBattery) {
        assert_relative_eq!(electric_battery.get_max_capacity(), 1.76);
    }

    #[rstest]
    /// Test that constructing a battery well above the low state-of-health
    /// threshold (battery_age 3, state of health 0.88) does not warn.
    fn test_init_no_warning_for_healthy_battery() {
        assert!(create_battery_with_age(3.).is_ok_with_no_warning());
    }

    #[rstest]
    /// Test that constructing a battery whose state of health falls below
    /// STATE_OF_HEALTH_LOW_WARNING_THRESHOLD (battery_age 22.6, state of health
    /// 0.096) warns, even though it is not fully degraded (state of health is
    /// not exactly 0).
    fn test_init_warns_below_low_state_of_health_threshold() {
        assert!(create_battery_with_age(22.6).is_ok_with_warning());
    }

    #[rstest]
    /// Test that a battery just above STATE_OF_HEALTH_LOW_WARNING_THRESHOLD
    /// (battery_age 22.4, state of health 0.104) does not warn.
    fn test_init_no_warning_just_above_low_state_of_health_threshold() {
        assert!(create_battery_with_age(22.4).is_ok_with_no_warning());
    }

    #[rstest]
    /// Test that a fully degraded battery (state of health 0 at battery_age
    /// 25) still warns, since it is also below the low state-of-health
    /// threshold.
    fn test_init_warns_for_fully_degraded_battery() {
        assert!(create_battery_with_age(25.).is_ok_with_warning());
    }

    #[rstest]
    /// Test that has_usable_capacity reflects whether state of health is above
    /// zero, and is consistent for a healthy battery, one fully degraded by age
    /// (battery_age 25), and one aged well beyond that point.
    fn test_has_usable_capacity(electric_battery: ElectricBattery) {
        assert!(electric_battery.has_usable_capacity());
        assert!(!create_battery_with_age(25.).unwrap().has_usable_capacity());
        assert!(!create_battery_with_age(100.).unwrap().has_usable_capacity());
    }

    #[rstest]
    /// Test that get_state_of_charge returns 0 rather than dividing by zero when
    /// the battery is fully degraded (state of health 0 at battery_age 25, so max
    /// capacity is 0).
    fn test_get_state_of_charge_zero_max_capacity() {
        let battery = create_battery_with_age(25.).unwrap();
        assert_eq!(battery.get_max_capacity(), 0.);
        assert_eq!(battery.get_state_of_charge(), 0.);
    }

    #[rstest]
    /// Test that charge_discharge_battery returns 0 for both charging and
    /// discharging, rather than dividing by zero, when the battery is fully
    /// degraded (state of health 0 at battery_age 25).
    fn test_charge_discharge_battery_zero_state_of_health(simulation_time: SimulationTime) {
        let timestep = simulation_time.iter().next().unwrap();

        let battery = create_battery_with_age(25.).unwrap();
        assert_eq!(battery.charge_discharge_battery(-1., None, timestep), 0.);
        assert_eq!(battery.charge_discharge_battery(1., None, timestep), 0.);
    }

    #[rstest]
    /// Test that a battery_age beyond the point where the state-of-health
    /// equation would go negative is still clamped to 0 and handled without error.
    fn test_charge_discharge_battery_beyond_zero_state_of_health(simulation_time: SimulationTime) {
        let timestep = simulation_time.iter().next().unwrap();

        let battery = create_battery_with_age(100.).unwrap();
        assert_eq!(battery.get_max_capacity(), 0.);
        assert_eq!(battery.get_state_of_charge(), 0.);
        assert_eq!(battery.charge_discharge_battery(-1., None, timestep), 0.);
        assert_eq!(battery.charge_discharge_battery(1., None, timestep), 0.);
    }

    #[rstest]
    fn test_timestep_end(electric_battery: ElectricBattery) {
        electric_battery
            .total_time_charging_current_timestep
            .store(10., Ordering::SeqCst);
        electric_battery.timestep_end();

        assert_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            0.
        );
    }

    #[rstest]
    fn test_limit_capacity_due_to_temp(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        let simulation_time = simulation_time.iter().next().unwrap();

        assert_relative_eq!(
            electric_battery.limit_capacity_due_to_temp(simulation_time),
            0.8496
        );

        let mut electric_battery_inside = electric_battery;
        electric_battery_inside.battery_location = BatteryLocation::Inside;

        assert_relative_eq!(
            electric_battery_inside.limit_capacity_due_to_temp(simulation_time),
            1.
        );
    }

    #[rstest]
    fn test_capacity_temp_equ() {
        assert_relative_eq!(ElectricBattery::capacity_temp_equ(5.), 0.9043);
        assert_relative_eq!(ElectricBattery::capacity_temp_equ(10.), 0.9476);
        assert_relative_eq!(ElectricBattery::capacity_temp_equ(20.), 1.);
        assert_relative_eq!(ElectricBattery::capacity_temp_equ(30.), 1.);
    }

    /// Test the charge_discharge_battery function including for overcharging and overdischarging.
    #[rstest]
    fn test_charge_discharge_battery(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        let simulation_time = simulation_time.iter().next().unwrap();
        // Supply to battery exceeds limit (return is energy consumed from supply). The 1.5 kWh
        // maximum charge is accepted, drawing 1.5 / 0.8 ** 0.5 = 1.6770509831 kWh from supply.
        assert_relative_eq!(
            electric_battery.charge_discharge_battery(-1_000., None, simulation_time),
            -1.6770509831248424,
            max_relative = 1e-7
        );
        // Demand on battery exceeds limit. At 0 °C the temperature factor is 0.8496, so
        // (1 - 0.8496) * 1.76 = 0.264704 kWh is inaccessible and discharge stops there,
        // delivering (1.5 - 0.264704) * 0.8 ** 0.5 = 1.1048823313 kWh.
        assert_relative_eq!(
            electric_battery.charge_discharge_battery(1_000., None, simulation_time),
            1.104882331333432,
            max_relative = 1e-7
        );
        // Normal charge (no more charging time available in timestep)
        assert_relative_eq!(
            electric_battery.charge_discharge_battery(-0.2, None, simulation_time),
            0.,
            max_relative = 1e-7
        );
        // Discharge with only inaccessible energy stored - nothing to deliver
        assert_relative_eq!(
            electric_battery.charge_discharge_battery(0.1, None, simulation_time),
            0.,
            max_relative = 1e-7
        );
    }

    #[rstest]
    /// Test that energy made inaccessible by cold is retained, not lost, and can be
    /// discharged once the battery is warm.
    fn test_cold_energy_inaccessible_until_warm(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        for (t_idx, t_it) in simulation_time.iter().enumerate() {
            if t_idx == 0 {
                // Charged to the 1.5 kWh maximum at 0 °C, where (1 - 0.8496) * 1.76 = 0.264704 kWh
                // is inaccessible: 1.5 - 0.264704 = 1.235296 kWh can be discharged
                electric_battery.charge_discharge_battery(-10., None, t_it);
                assert_eq!(
                    electric_battery.get_energy_stored_accessible(t_it),
                    1.235296
                );
                // Discharged down to the floor, nothing more can be discharged, and the 0.264704
                // kWh below it is still stored
                electric_battery.charge_discharge_battery(10., None, t_it);
                assert_eq!(electric_battery.get_energy_stored_accessible(t_it), 0.0);
                assert_relative_eq!(
                    electric_battery.get_state_of_charge(),
                    0.264704 / 1.76,
                    max_relative = 1e-7
                );
            }
            if t_idx == 7 {
                // At 20 °C the temperature factor is 1, so the 0.264704 kWh still stored is all
                // accessible, and 0.264704 * 0.8 ** 0.5 = 0.2367584552 kWh is delivered
                assert_relative_eq!(
                    electric_battery.get_energy_stored_accessible(t_it),
                    0.264704,
                    max_relative = 1e-7
                );
                assert_relative_eq!(
                    electric_battery.charge_discharge_battery(10., None, t_it),
                    0.23675845516644167,
                    max_relative = 1e-7
                );
                assert_eq!(electric_battery.get_state_of_charge(), 0.0);
            }
            electric_battery.timestep_end();
        }
    }

    #[rstest]
    fn test_charge_discharge_battery_below_minimum_charge_rate(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        // Test that the battery is not charged when below the minimum charge rate
        let simulation_time = simulation_time.iter().next().unwrap();
        let mut electric_battery = electric_battery;
        electric_battery.minimum_charge_rate = 20.;
        electric_battery.charge_discharge_battery(-10., None, simulation_time);

        assert_eq!(
            electric_battery.charge_discharge_battery(10., None, simulation_time),
            0.
        );
    }

    #[rstest]
    fn test_charge_discharge_battery_no_grid(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        let simulation_time = simulation_time.iter().next().unwrap();
        electric_battery.charge_discharge_battery(-10., true.into(), simulation_time);

        assert_relative_eq!(
            electric_battery.charge_discharge_battery(10., true.into(), simulation_time),
            0.,
        );
    }

    #[rstest]
    fn test_charge_discharge_battery_grid(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        let simulation_time = simulation_time.iter().next().unwrap();
        electric_battery.charge_discharge_battery(-10., false.into(), simulation_time);

        // Discharges from 1.5 kWh down to the 0.264704 kWh made inaccessible by cold at 0 °C:
        // (1.5 - 0.264704) * 0.8 ** 0.5 = 0.2367584552 kWh is delivered
        assert_relative_eq!(
            electric_battery.charge_discharge_battery(10., false.into(), simulation_time),
            1.104882331333432,
        );
    }

    #[rstest]
    fn test_charge_discharge_battery_total_time(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        let simulation_time = simulation_time.iter().next().unwrap();
        electric_battery.charge_discharge_battery(1., None, simulation_time);

        assert_relative_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            0.,
        );

        electric_battery.charge_discharge_battery(-1., None, simulation_time);

        assert_relative_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            2. / 3.
        );

        electric_battery.charge_discharge_battery(1., None, simulation_time);

        assert_relative_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            2. / 3.
        );
    }

    #[rstest]
    fn test_charge_discharge_battery_total_time_no_charge(
        electric_battery: ElectricBattery,
        simulation_time: SimulationTime,
    ) {
        let simulation_time = simulation_time.iter().next().unwrap();
        let mut electric_battery = electric_battery;
        electric_battery.minimum_charge_rate = 20.;
        electric_battery.charge_discharge_battery(1., None, simulation_time);

        assert_relative_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            0.
        );

        electric_battery.charge_discharge_battery(-1., None, simulation_time);

        assert_relative_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            0.
        );

        electric_battery.charge_discharge_battery(1., None, simulation_time);

        assert_relative_eq!(
            electric_battery
                .total_time_charging_current_timestep
                .load(Ordering::SeqCst),
            0.
        );
    }
}
