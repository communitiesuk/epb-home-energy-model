//! This module provides the base behaviour for dry core heat storage systems.
//! This includes the common functionality for electrical storage and discharge
//! that is shared between Electric Storage Heaters and Dry Core Heat Batteries.

use crate::core::common::{WaterSupply, WaterSupplyBehaviour};
use crate::core::controls::time_control::{
    ChargeControl, CompositeRangeTimeControl, ControlSetPoint,
};
use crate::core::energy_supply::energy_supply::{EnergySupply, EnergySupplyConnection};
use crate::core::heating_systems::common::HeatingServiceType;
use crate::core::heating_systems::storage_tank::THERMAL_CONSTANTS_F_STO_M;
use crate::core::material_properties::WATER;
use crate::core::simulation_time::Timestep;
use crate::core::solvers::solve_ivp::TerminatingEvent;
use crate::core::solvers::{
    interp1d, solve_ivp::solve_ivp, solve_ivp::OdeResult, solve_ivp::TerminateDirection,
    Interp1dFillValue, LinearInterpolator, SharedInterpolationFunction,
};
use crate::core::units::{
    HOURS_PER_DAY, KILOJOULES_PER_KILOWATT_HOUR, SECONDS_PER_HOUR, WATTS_PER_KILOWATT,
};
use crate::core::water_heat_demand::misc::{
    calculate_volume_weighted_average_temperature, water_demand_to_kwh, WaterEventResult,
};
use crate::corpus::{ResultParamValue, ResultsAnnual, ResultsPerTimestep};
use crate::input::{ControlLogicType, HeatBattery};
use crate::statistics::{linspace, np_interp};
use accurate::{sum::Sum2, traits::*};
use anyhow::bail;
use approx::relative_eq;
use arcstr::ArcStr;
use atomic_float::AtomicF64;
use educe::Educe;
use either::Either;
use indexmap::IndexMap;
use itertools::Itertools;
use parking_lot::RwLock;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Weak};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum OutputMode {
    Min,
    Max,
}

type SharedPowerFunction = SharedInterpolationFunction;

#[derive(Educe)]
#[educe(Debug)]
pub(crate) struct HeatStorageDryCore {
    pwr_in: f64,
    storage_capacity: f64,
    n_units: u32,
    charge_control: Arc<ChargeControl>,
    dry_core_min_output: Vec<[f64; 2]>,
    dry_core_max_output: Vec<[f64; 2]>,
    state_of_charge: AtomicF64,
    energy_in: AtomicF64,
    demand_met: AtomicF64,
    demand_unmet: AtomicF64,
    soc_max_array: Vec<f64>,
    power_max_array: Vec<f64>,
    soc_min_array: Vec<f64>,
    power_min_array: Vec<f64>,
    #[educe(Debug(ignore))]
    power_max_func: SharedPowerFunction,
    #[educe(Debug(ignore))]
    power_min_func: SharedPowerFunction,
    heat_retention_ratio: f64,
    // weak reference back to value that is composing this struct, as we need two-way references
    owner: Option<Weak<dyn HeatBatteryDryCoreCommonBehaviour>>,
}

impl HeatStorageDryCore {
    /// * `pwr_in`               -- in kW (Charging)
    /// * `storage_capacity`     -- in kWh
    /// * `n_units`              -- number of units installed
    /// * `charge_control`       -- reference to a ChargeControl object
    /// * `dry_core_min_output`       -- Data from test showing the output from the storage heater when not actively
    ///                                outputting heat, i.e. case losses only (with units kW)
    /// * `dry_core_max_output`       -- Data from test showing the output from the storage heater when it is actively
    ///                                outputting heat, e.g. damper open / fan running (with units kW)
    /// * `state_of_charge_init` -- state of charge at initialisation of dry core heat storage
    pub(crate) fn new(
        pwr_in: f64,
        storage_capacity: f64,
        n_units: u32,
        charge_control: Arc<ChargeControl>,
        dry_core_min_output: Vec<[f64; 2]>,
        dry_core_max_output: Vec<[f64; 2]>,
        state_of_charge_init: f64,
    ) -> anyhow::Result<Self> {
        // Convert dry_core_max_output to vecs without sorting
        let soc_max_array = dry_core_max_output.iter().map(|f| f[0]).collect_vec();
        let power_max_array = dry_core_max_output.iter().map(|f| f[1]).collect_vec();

        // Convert dry_core_min_output to vecs without sorting
        let soc_min_array = dry_core_min_output.iter().map(|f| f[0]).collect_vec();
        let power_min_array = dry_core_min_output.iter().map(|f| f[1]).collect_vec();

        // Validate that both SOC arrays are in strictly increasing order
        if !soc_max_array
            .iter()
            .zip(soc_max_array.iter().skip(1))
            .all(|(a, b)| a <= b)
        {
            bail!("dry_core_max_output SOC values must be in increasing order (from 0.0 to 1.0).");
        }

        if !soc_min_array
            .iter()
            .zip(soc_min_array.iter().skip(1))
            .all(|(a, b)| a <= b)
        {
            bail!("dry_core_min_output SOC values must be in increasing order (from 0.0 to 1.0).");
        }

        // Validate that both SOC arrays start at 0.0 and end at 1.0
        if !relative_eq!(*soc_max_array.first().unwrap(), 0., max_relative = 1e-9) {
            bail!("The first SOC value in dry_core_max_output must be 0.0 (fully discharged).");
        }

        if !relative_eq!(*soc_max_array.last().unwrap(), 1., max_relative = 1e-9) {
            bail!("The last SOC value in dry_core_max_output must be 1.0 (fully charged).");
        }

        if !relative_eq!(*soc_min_array.first().unwrap(), 0., max_relative = 1e-9) {
            bail!("The first SOC value in dry_core_min_output must be 0.0 (fully discharged).");
        }

        if !relative_eq!(*soc_min_array.last().unwrap(), 1., max_relative = 1e-9) {
            bail!("The last SOC value in dry_core_min_output must be 1.0 (fully charged).");
        }

        // Validate that for any SOC, power_max >= power_min
        // Sample a fine grid of SOCs and ensure power_max >= power_min
        {
            let all_correct: bool = {
                let fine_soc = linspace(0.0, 1.0, 100);

                let power_max_fine = interp1d(
                    soc_max_array.clone(),
                    power_max_array.clone(),
                    Interp1dFillValue::Extrapolate,
                )(&fine_soc);

                let power_min_fine = interp1d(
                    soc_min_array.clone(),
                    power_min_array.clone(),
                    Interp1dFillValue::FillValues((0., 0.)),
                )(&fine_soc);

                power_max_fine
                    .into_iter()
                    .zip(power_min_fine)
                    .all(|(x, y)| x >= y)
            };

            if !all_correct {
                bail!("At all SOC levels, dry_core_max_output must be >= dry_core_min_output.");
            }
        }

        let (start_power_max_array, end_power_max_array) =
            if let (Some(start_power_max_array), Some(end_power_max_array)) =
                (power_max_array.first(), power_max_array.last())
            {
                (*start_power_max_array, *end_power_max_array)
            } else {
                bail!("power_max_array must not be empty for dry core heat battery.");
            };

        let power_max_func = interp1d(
            soc_max_array.clone(),
            power_max_array.clone(),
            Interp1dFillValue::FillValues((start_power_max_array, end_power_max_array)),
        );

        let (start_power_min_array, end_power_min_array) =
            if let (Some(start_power_min_array), Some(end_power_min_array)) =
                (power_min_array.first(), power_min_array.last())
            {
                (*start_power_min_array, *end_power_min_array)
            } else {
                bail!("power_min_array must not be empty for dry core heat battery.");
            };

        let power_min_func = interp1d(
            soc_min_array.clone(),
            power_min_array.clone(),
            Interp1dFillValue::FillValues((start_power_min_array, end_power_min_array)),
        );

        let heat_retention_ratio = Self::heat_retention_output(
            &soc_min_array,
            Arc::clone(&power_min_func),
            storage_capacity,
        )?;

        Ok(Self {
            pwr_in,
            storage_capacity,
            n_units,
            charge_control,
            dry_core_min_output: dry_core_min_output.clone(),
            dry_core_max_output: dry_core_max_output.clone(),
            state_of_charge: AtomicF64::new(state_of_charge_init),
            energy_in: AtomicF64::new(0.0),
            demand_met: AtomicF64::new(0.0),
            demand_unmet: AtomicF64::new(0.0),
            soc_max_array,
            power_max_array,
            soc_min_array,
            power_min_array,
            power_max_func,
            power_min_func,
            heat_retention_ratio,
            owner: None,
        })
    }

    pub(super) fn heat_retention_output(
        soc_array: &[f64],
        power_min_func: SharedPowerFunction,
        storage_capacity: f64,
    ) -> anyhow::Result<f64> {
        // Simulates the heat retention over 16 hours in OutputMode.MIN.

        // Starts with a SOC of 1.0 and calculates the SOC after 16 hours.
        // This is a self-contained function, and the SOC is not stored in self.__state_of_charge.

        // :return: Final SOC after 16 hours.

        // Set initial state of charge to 1.0 (fully charged)
        let initial_soc = [1.0];

        // Total time for the simulation (16 hours)
        let total_time = 16.0; // This is the value from BS EN 60531 for determining heat retention ability

        let power_values = power_min_func(soc_array);

        let power_interp = LinearInterpolator::new(soc_array, &power_values);

        // Define the ODE for SOC and energy delivered (no charging, only discharging)
        let soc_ode = |_t: f64, y: &[f64; 1]| -> [f64; 1] {
            // Ensure SOC stays within bounds
            let soc = clip(y[0], 0., 1.);

            // Discharging: calculate power used based on SOC
            let discharge_rate: f64 = -power_interp.interp(soc);

            // Track the total energy delivered (discharged energy)
            let ddelivered_dt = -discharge_rate; // Energy delivered (positive value)

            // SOC rate of change (discharging), divided by storage capacity
            [-ddelivered_dt / storage_capacity]
        };

        let sol = solve_ivp(
            soc_ode,
            (0., total_time),
            initial_soc,
            &[],
            1e-1.into(),
            1e-3.into(),
        )?;

        let OdeResult { y, .. } = sol;

        // Final state of charge after 16 hours
        let final_soc = y[0];

        // Clip the final SOC to ensure it's between 0 and 1

        Ok(clip(final_soc, 0., 1.))
    }

    pub(crate) fn energy_output(
        &self,
        mode: OutputMode,
        time_remaining: Option<f64>,
        target_energy: Option<f64>,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64, f64, f64)> {
        let (soc_array, power_func) = match mode {
            OutputMode::Min => (&self.soc_min_array, Arc::clone(&self.power_min_func)),
            OutputMode::Max => (&self.soc_max_array, Arc::clone(&self.power_max_func)),
        };

        let power_values = power_func(soc_array);

        // Set up interpolation function for Power vs SOC
        let power_interp = LinearInterpolator::new(soc_array, &power_values);

        // Charging: determine the maximum power available for charging
        let target_charge = self.target_electric_charge(timestep);
        let (charge_rate, soc_max) = if target_charge > 0. {
            (self.pwr_in, target_charge)
        } else {
            (0., 1.)
        };

        let storage_capacity = self.storage_capacity;

        // Define the ODE for SOC, total energy charged, and total energy delivered
        let soc_ode = |_t: f64, y: &[f64; 3]| -> [f64; 3] {
            let soc = y[0];
            let _energy_charged = y[1];
            let _energy_delivered = y[2];

            // Ensure soc stays within bounds
            let soc = clip(soc, 0., soc_max);

            let soc = if relative_eq!(soc, 0.0, max_relative = 1e-9, epsilon = 1e-10) {
                0.0
            } else {
                soc
            };
            let soc = if relative_eq!(soc, soc_max, max_relative = 1e-9, epsilon = 1e-10) {
                soc_max
            } else {
                soc
            };

            // Discharging: calculate power used based on SOC
            let discharging_rate = -power_interp.interp(soc);

            // Track the total energy delivered (discharged energy)
            let ddelivered_dt = -discharging_rate;

            // Track the total energy charged
            let dcharged_dt = if soc < soc_max {
                charge_rate
            } else {
                ddelivered_dt.min(charge_rate)
            };
            // Net SOC rate of change (discharge + charge), divided by storage capacity
            let dsoc_dt = (-ddelivered_dt + dcharged_dt) / storage_capacity;

            [dsoc_dt, dcharged_dt, ddelivered_dt]
        };

        // Event function to stop the solver when SOC reaches 0
        let soc_zero_func = |_t: f64, y: &[f64; 3]| -> f64 { y[0] };
        let soc_zero_event =
            TerminatingEvent::new(&soc_zero_func, Some(TerminateDirection::Negative));

        // The first solve owns its event in `events`; use a separate event for
        // the passive continuation solve.
        let func = |_t, y: &[f64; _]| -> f64 { y[0] };
        let soc_zero_event_passive =
            TerminatingEvent::new(&func, Some(TerminateDirection::Negative));

        // Event function to stop when target energy is delivered
        let target_energy_func = |_t: f64, y: &[f64; 3]| -> f64 {
            let energy_delivered = y[2];
            if let Some(target_energy) = target_energy {
                target_energy - energy_delivered
            } else {
                1.0
            }
        };
        let target_energy_event =
            TerminatingEvent::new(&target_energy_func, Some(TerminateDirection::Negative));

        let mut events = vec![soc_zero_event];
        if target_energy.is_some_and(|target_energy| {
            target_energy > 0.0
                && !relative_eq!(target_energy, 0.0, max_relative = 1e-9, epsilon = 1e-10)
        }) {
            events.push(target_energy_event);
        }

        let power_min_func = Arc::clone(&self.power_min_func);
        // Passive continuation after discharge target is met. Runs as a
        // separate solve from soc_after_discharge for the remaining time, so charging
        // is not coupled to when the discharge demand happens to be satisfied.
        let soc_ode_passive = move |_t: f64, y: &[f64; 2]| -> [f64; 2] {
            let mut soc = y[0];
            soc = soc.clamp(0.0, soc_max);
            if (soc - soc_max).abs() < 1e-10 {
                soc = soc_max;
            }

            let dlost_dt = power_min_func(&[soc])[0];

            let dcharged_dt = if soc < soc_max {
                charge_rate
            } else {
                dlost_dt.min(charge_rate)
            };

            let dsoc_dt = (-dlost_dt + dcharged_dt) / storage_capacity;

            [dsoc_dt, dcharged_dt]
        };

        // Set initial conditions
        let current_soc = self.state_of_charge.load(Ordering::SeqCst);
        let initial_energy_charged = 0.0; // No energy charged initially
        let initial_energy_delivered = 0.0; // No energy charged initially
        let time_remaining = time_remaining.unwrap_or(timestep.step);

        // Solve the ODE for SOC, cumulative energy charged, and cumulative energy delivered
        let sol = solve_ivp(
            soc_ode,
            (0., time_remaining),
            [
                current_soc,
                initial_energy_charged,
                initial_energy_delivered,
            ],
            &events,
            1e-4.into(),
            1e-6.into(),
        )?;

        let OdeResult {
            y: y_final,
            event,
            t,
        } = sol;

        let mut final_soc = y_final[0];

        // Total energy charged during the timestep
        let mut total_energy_charged = y_final[1];

        // Total energy delivered during the timestep
        let total_energy_delivered = y_final[2];

        // Determine actual time used
        let target_energy_reached_early = if target_energy.is_some() {
            if let Some((event_idx, _)) = event {
                event_idx > 0
            } else {
                false
            }
        } else {
            false
        };

        let time_used = event.map_or(t, |(_, root)| root);

        // Charging is governed by the charge-control window, not by discharge demand.
        // When the discharge target was reached early, run the passive continuation.
        if target_energy_reached_early && charge_rate > 0. {
            let time_after = time_remaining - event.expect("if target_energy_reached_early is true we can expected to have this present").1;
            if charge_rate > 0. && time_after > 0. {
                let sol_2 = solve_ivp(
                    &soc_ode_passive,
                    (0., time_after),
                    *&[final_soc, 0.],
                    &[soc_zero_event_passive],
                    1e-4.into(),
                    1e-6.into(),
                )?;

                let OdeResult { y: y_final, .. } = sol_2;
                total_energy_charged += y_final[1];
                final_soc = y_final[0];
            }
        }

        Ok((
            total_energy_delivered,
            time_used,
            total_energy_charged,
            final_soc,
        ))
    }

    fn energy_output_with_losses(
        &self,
        mode: OutputMode,
        time_remaining: Option<f64>,
        target_energy: Option<f64>,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64, f64, f64, f64)> {
        let (soc_array, power_func) = match mode {
            OutputMode::Min => (&self.soc_min_array, Arc::clone(&self.power_min_func)),
            OutputMode::Max => (&self.soc_max_array, Arc::clone(&self.power_max_func)),
        };

        let power_interp = LinearInterpolator::new(soc_array, &power_func(soc_array));

        let power_min_interp = LinearInterpolator::new(
            &self.soc_min_array,
            &(self.power_min_func)(&self.soc_min_array),
        );

        // Charging: determine the maximum power available for charging
        let target_charge = self.target_electric_charge(timestep);
        let (charge_rate, soc_max) = if target_charge > 0.
            && !relative_eq!(target_charge, 0.0, max_relative = 1e-9, epsilon = 1e-10)
        {
            (self.pwr_in, target_charge)
        } else {
            (0., 1.)
        };

        let storage_capacity = self.storage_capacity;

        // Define the ODE for SOC, total energy charged, and total energy delivered
        let soc_ode = |_t: f64, y: &[f64; 4]| -> [f64; 4] {
            let soc = y[0];
            let _energy_charged = y[1];
            let _energy_delivered = y[2];
            let _energy_lost = y[3];

            // Ensure soc stays within bounds
            let soc = clip(soc, 0., soc_max);

            let (ddelivered_dt, dlost_dt) = match mode {
                OutputMode::Max => {
                    // Total power output when actively delivering
                    let total_discharge_rate: f64 = power_interp.interp(soc);

                    // Calculate the instantaneous loss rate (always based on MIN output)
                    let loss_rate = power_min_interp.interp(soc);

                    // The useful energy delivered is the difference between MAX and MIN
                    // (since MIN represents the losses that happen anyway)
                    let useful_discharge_rate = total_discharge_rate - loss_rate;
                    (useful_discharge_rate, loss_rate)
                }
                OutputMode::Min => (0.0, power_interp.interp(soc)),
            };

            let dcharged_dt = if soc < soc_max {
                charge_rate
            } else if target_charge > 0. {
                (ddelivered_dt + dlost_dt).min(charge_rate)
            } else {
                0.0
            };

            // Net SOC rate of change
            let dsoc_dt = (-ddelivered_dt - dlost_dt + dcharged_dt) / storage_capacity;

            [dsoc_dt, dcharged_dt, ddelivered_dt, dlost_dt]
        };

        // Event function to stop the solver when SOC reaches 0
        let soc_zero_func = |_t: f64, y: &[f64; 4]| -> f64 { y[0] };
        let soc_zero_event =
            TerminatingEvent::new(&soc_zero_func, TerminateDirection::Negative.into());

        // Event function to stop when target energy is delivered
        let target_energy_func = |_t: f64, y: &[f64; 4]| -> f64 {
            let energy_delivered = y[2];
            if let Some(target_energy) = target_energy {
                target_energy - energy_delivered
            } else {
                1.0
            }
        };
        let target_energy_event =
            TerminatingEvent::new(&target_energy_func, TerminateDirection::Negative.into());

        let mut events = vec![soc_zero_event];
        if target_energy.is_some_and(|target_energy| target_energy > 0.0) {
            events.push(target_energy_event);
        }

        // Initial conditions
        let current_soc = self.state_of_charge.load(Ordering::SeqCst);
        let initial_conditions = [current_soc, 0.0, 0.0, 0.0];
        let time_remaining = time_remaining.unwrap_or(timestep.step);

        // Solve the ODE for SOC, cumulative energy charged, and cumulative energy delivered
        let sol = solve_ivp(
            soc_ode,
            (0., time_remaining),
            initial_conditions,
            &events,
            1e-4.into(),
            1e-6.into(),
        )?;

        let OdeResult {
            y: last_y,
            event,
            t,
        } = sol;

        let final_soc = last_y[0];

        // Total energy charged during the timestep
        let total_energy_charged = last_y[1];

        // Total energy delivered during the timestep
        let total_energy_delivered = last_y[2];

        let total_energy_lost = last_y[3];

        // Determine actual time used
        let time_used = event.map_or(t, |(_, t_event)| t_event);

        Ok((
            total_energy_delivered,
            time_used,
            total_energy_charged,
            final_soc,
            total_energy_lost,
        ))
    }

    pub(crate) fn target_electric_charge(&self, timestep: Timestep) -> f64 {
        // Calculates target charge from potential to charge system

        let charge_control = &self.charge_control;

        let logic_type = charge_control.logic_type();

        let temp_air = self.owner().get_temp_for_charge_control();

        match logic_type {
            ControlLogicType::Manual => {
                // Implements the "Manual" control logic for ESH
                charge_control.target_charge(timestep, None)
            }
            ControlLogicType::Automatic => {
                // Implements the "Automatic" control logic for ESH
                // Automatic charge control can be achieved using internal thermostat(s) to
                // control the extent of charging of the heaters.
                // Availability of electricity to the heaters may be controlled by the electricity
                // supplier on the basis of daily weather predictions (see 24-hour tariff, 12.4.3);
                // this should be treated as automatic charge control.
                // This is currently included by the schedule parameter in charge control object

                // TODO (from Python): Check and implement if external temperature sensors are also used for Automatic controls.
                charge_control.target_charge(timestep, temp_air)
            }
            ControlLogicType::Celect => {
                // Implements the "CELECT" control logic for ESH
                // A CELECT-type controller has electronic sensors throughout the dwelling linked
                // to a central control device. It monitors the individual room sensors and optimises
                // the charging of all the storage heaters individually (and may select direct acting
                // heaters in preference to storage heaters).
                charge_control.target_charge(timestep, temp_air)
            }
            ControlLogicType::Hhrsh => {
                // Implements the "HHRSH" control logic for ESH
                // A ‘high heat retention storage heater’ is one with heat retention not less
                // than 45% measured according to BS EN 60531. It incorporates a timer, electronic
                // room thermostat and fan to control the heat output. It is also able to estimate
                // the next day’s heating demand based on external temperature, room temperature
                // settings and heat demand periods.

                let energy_to_store = charge_control.energy_to_store(
                    self.demand_met.load(Ordering::SeqCst)
                        + self.demand_unmet.load(Ordering::SeqCst),
                    self.owner().get_zone_setpoint(),
                    timestep,
                );

                // None means not enough past data to do the calculation (Initial 24h of the calculation)
                // We go for a full load of the hhrsh
                let energy_to_store = energy_to_store.unwrap_or(self.pwr_in * HOURS_PER_DAY as f64);

                let target_charge_hhrsh = if energy_to_store > 0. {
                    let current_state_of_charge = self.state_of_charge.load(Ordering::SeqCst);
                    let energy_stored = current_state_of_charge * self.storage_capacity; // kWh

                    let energy_to_add = if self.heat_retention_ratio <= 0. {
                        self.storage_capacity - energy_stored // kWh
                    } else {
                        (1.0 / self.heat_retention_ratio) * (energy_to_store - energy_stored)
                        // kWh
                    };
                    let target_charge_hhrsh =
                        current_state_of_charge + energy_to_add / self.storage_capacity;
                    clip(target_charge_hhrsh, 0., 1.)
                } else {
                    0.
                };

                // target_charge (from input file, or zero when control is off) applied here
                // is treated as an upper limit for target charge
                charge_control
                    .target_charge(timestep, None)
                    .min(target_charge_hhrsh)
            }
            ControlLogicType::HeatBattery => {
                // Implements the "HEAT_BATTERY" control logic
                // A 'high heat retention storage battery' is one with heat retention not less
                // than 45% measured according to BS EN 60531. It incorporates a timer
                // and fan to control the heat output. It is also able to estimate
                // the next day's heating demand based on external temperature, room temperature
                // settings and heat demand periods.

                let energy_to_store = charge_control.energy_to_store(
                    self.demand_met() + self.demand_unmet(),
                    self.get_zone_setpoint(),
                    timestep,
                );

                // None means not enough past data to do the calculation (Initial 24h of the calculation)
                // We go for a full load of the heat battery
                let energy_to_store = energy_to_store.unwrap_or(self.pwr_in * HOURS_PER_DAY as f64);

                let target_charge_hb = if energy_to_store > 0. {
                    let heat_retention_ratio = self.heat_retention_ratio;

                    let energy_stored = self.state_of_charge() * self.storage_capacity;

                    let energy_to_add = if self.heat_retention_ratio <= 0. {
                        self.storage_capacity - energy_stored
                    } else {
                        (1.0 / heat_retention_ratio) * (energy_to_store - energy_stored)
                    };

                    let target_charge_hb =
                        self.state_of_charge() + energy_to_add / self.storage_capacity;
                    clip(target_charge_hb, 0., 1.)
                } else {
                    0.
                };

                // target_charge (from input, or zero when control is off) applied here
                // is treated as an upper limit for target charge
                charge_control
                    .target_charge(timestep, None)
                    .min(target_charge_hb)
            }
        }
    }

    /// Resolve a reference to the owner
    fn owner(&self) -> Arc<dyn HeatBatteryDryCoreCommonBehaviour> {
        // we don't expect this reference to be broken as this and owner should have roughly same lifetimes
        self.owner
            .as_ref()
            .expect("storage struct should not be used without having set an owner on it")
            .upgrade()
            .unwrap()
    }

    pub(super) fn set_owner(&mut self, owner: Arc<dyn HeatBatteryDryCoreCommonBehaviour>) {
        self.owner.replace(Arc::downgrade(&owner));
    }

    pub(super) fn state_of_charge(&self) -> f64 {
        self.state_of_charge.load(Ordering::SeqCst)
    }

    pub(super) fn set_state_of_charge(&self, mut soc: f64) {
        if relative_eq!(soc, 0., max_relative = 1e-09, epsilon = 1e-10) {
            soc = 0.;
        }

        self.state_of_charge
            .store(clip(soc, 0.0, 1.0), Ordering::SeqCst);
    }

    pub(super) fn demand_met(&self) -> f64 {
        self.demand_met.load(Ordering::SeqCst)
    }

    pub(super) fn set_demand_met(&self, demand_met: f64) {
        self.demand_met.store(demand_met, Ordering::SeqCst);
    }

    pub(super) fn demand_unmet(&self) -> f64 {
        self.demand_unmet.load(Ordering::SeqCst)
    }

    pub(super) fn set_demand_unmet(&self, demand_unmet: f64) {
        self.demand_unmet.store(demand_unmet, Ordering::SeqCst);
    }

    fn power_max_func(&self, soc: f64) -> f64 {
        // TODO: confirm this logic - it's quite different from the Python
        np_interp(soc, &self.soc_max_array, &self.power_max_array)
    }

    fn power_min_func(&self, soc: f64) -> f64 {
        // TODO: confirm this logic - it's quite different from the Python
        np_interp(soc, &self.soc_min_array, &self.power_min_array)
    }

    fn get_zone_setpoint(&self) -> f64 {
        self.owner().get_zone_setpoint()
    }

    pub(super) fn storage_capacity(&self) -> f64 {
        self.storage_capacity
    }

    pub(super) fn n_units(&self) -> u32 {
        self.n_units
    }

    #[cfg(test)]
    pub(super) fn set_heat_retention_ratio(&mut self, ratio: f64) {
        self.heat_retention_ratio = ratio;
    }
}

// replicate numpy's clip function
pub(crate) fn clip(n: f64, min: f64, max: f64) -> f64 {
    if n < min {
        min
    } else if n > max {
        max
    } else {
        n
    }
}

/// A trait that will need to be implemented by any type that uses HeatBatteryDryCore in
/// every case. This is written as the equivalent of the mechanism in the upstream Python
/// whereby there are abstract methods that are called within HeatBatteryDryCore.
pub(crate) trait HeatBatteryDryCoreCommonBehaviour: Send + Sync {
    /// Get temperature for charge control calculations
    fn get_temp_for_charge_control(&self) -> Option<f64>;

    /// Get zone setpoint for HHRSH calculations.
    fn get_zone_setpoint(&self) -> f64;
}

#[derive(Clone, Debug)]
pub(crate) struct HeatBatteryDryCoreService {
    control: Option<Either<CompositeRangeTimeControl, ControlSetPoint>>,
}

impl HeatBatteryDryCoreService {
    pub(crate) fn new(control: Option<Either<CompositeRangeTimeControl, ControlSetPoint>>) -> Self {
        Self { control }
    }

    fn is_on(&self, simtime: Timestep) -> bool {
        self.control
            .as_ref()
            .map(|control| match control {
                Either::Left(c) => c.is_on(simtime),
                Either::Right(c) => c.is_on(simtime),
            })
            .unwrap_or(true)
    }
}

trait HeatBatteryDryCoreServiceBehaviour {
    fn is_on(&self, simtime: Timestep) -> bool;
}

#[derive(Debug, Clone)]
pub(crate) struct HeatBatteryDryCoreServiceWaterRegular {
    core_service: HeatBatteryDryCoreService,
    heat_battery: Arc<HeatBatteryDryCore>,
    service_name: ArcStr,
    control: CompositeRangeTimeControl,
}

impl HeatBatteryDryCoreServiceWaterRegular {
    pub(crate) fn new(
        heat_battery: Arc<HeatBatteryDryCore>,
        service_name: ArcStr,
        control: CompositeRangeTimeControl,
    ) -> Self {
        Self {
            core_service: HeatBatteryDryCoreService::new(either::Left(control.clone()).into()),
            heat_battery,
            service_name,
            control,
        }
    }

    pub(crate) fn setpnt(&self, simtime: Timestep) -> (Option<f64>, Option<f64>) {
        self.control.setpnt(simtime)
    }

    /// Demand energy (in kWh) from the heat_battery
    ///
    /// Args:
    ///     energy_demand: energy demand, in kWh
    ///     temp_flow: flow temperature, in deg C
    ///     temp_return: return temperature, in deg C
    ///     update_heat_source_state: if True, persist the heat battery state
    ///         updated by this call (set False for trial calculations)
    ///     ignore_standard_ctrl: if True, treat the service as on regardless of the
    ///         minimum-setpoint time-control gate, because the storage tank's
    ///         charging deadband has already authorised heating.
    pub(crate) fn demand_energy(
        &self,
        energy_demand: f64,
        temp_flow: Option<f64>,
        temp_return: f64,
        update_heat_source_state: Option<bool>,
        simtime: Timestep,
        ignore_standard_ctrl: Option<bool>,
    ) -> anyhow::Result<f64> {
        let update_heat_source_state = update_heat_source_state.unwrap_or(true);
        let ignore_standard_ctrl = ignore_standard_ctrl.unwrap_or(false);

        let service_on = self.core_service.is_on(simtime) || ignore_standard_ctrl;
        let energy_demand = if service_on { energy_demand } else { 0.0 };

        self.heat_battery.demand_energy(
            self.service_name.as_str(),
            HeatingServiceType::DomesticHotWaterRegular,
            energy_demand,
            temp_return,
            temp_flow,
            service_on,
            None,
            update_heat_source_state.into(),
            simtime,
        )
    }

    /// Calculate the maximum energy output of the heat_battery
    ///
    /// Args:
    ///     temp_flow: flow temperature, in deg C
    ///     temp_return: return temperature, in deg C
    ///     ignore_standard_ctrl: if True, bypass the minimum-setpoint time-control
    ///         gate because the storage tank's charging deadband has already
    ///         authorised heating.
    pub(crate) fn energy_output_max(
        &self,
        temp_flow: f64,
        _temp_return: f64,
        simtime: Timestep,
        ignore_standard_ctrl: Option<bool>,
    ) -> anyhow::Result<f64> {
        let ignore_standard_ctrl = ignore_standard_ctrl.unwrap_or(false);
        let service_on = self.core_service.is_on(simtime) || ignore_standard_ctrl;
        if !service_on {
            return Ok(0.0);
        }

        self.heat_battery
            .energy_output_max(temp_flow, None, simtime)
    }
}

/// A struct to represent a direct water heating service provided by a dry core heat battery.
///
/// This is similar to a combi boiler or HIU providing hot water on demand.
#[derive(Debug)]
pub struct HeatBatteryDryCoreServiceWaterDirect {
    core_service: HeatBatteryDryCoreService,
    heat_battery: Arc<HeatBatteryDryCore>,
    service_name: ArcStr,
    setpoint_temp: f64,
    cold_feed: WaterSupply,
}

impl HeatBatteryDryCoreServiceWaterDirect {
    fn new(
        heat_battery: Arc<HeatBatteryDryCore>,
        service_name: &str,
        setpoint_temp: f64,
        cold_feed: WaterSupply,
    ) -> Self {
        Self {
            core_service: HeatBatteryDryCoreService::new(None),
            heat_battery,
            service_name: service_name.into(),
            setpoint_temp,
            cold_feed,
        }
    }

    pub(crate) fn get_cold_water_source(&self) -> &WaterSupply {
        &self.cold_feed
    }

    /// Return temperature of hot water at outlet
    pub(crate) fn get_temp_hot_water(
        &self,
        volume_req: f64,
        volume_req_already: Option<f64>,
        simtime: Timestep,
    ) -> anyhow::Result<Vec<(f64, f64)>> {
        let volume_req_already = volume_req_already.unwrap_or(0.0);

        if relative_eq!(volume_req, 0.0, epsilon = 1e-10, max_relative = 1e-9) {
            bail!("volume_req must be non-zero");
        }

        let temp_hot_water = |volume| -> anyhow::Result<f64> {
            let list_temp_vol = self.cold_feed.get_temp_cold_water(volume, simtime)?;
            let inlet_temp =
                calculate_volume_weighted_average_temperature(list_temp_vol, volume.into(), None)?;

            Ok(self
                .heat_battery
                .get_temp_hot_water(inlet_temp, volume, self.setpoint_temp))
        };

        let volume_req_cumulative = volume_req + volume_req_already;
        let temp_hot_water_cumulative = temp_hot_water(volume_req_cumulative)?;

        // Base temperature on the part of the draw-off for volume_req, and
        // ignore any volume previously considered
        let temp_hot_water_req = if relative_eq!(
            volume_req_already,
            0.0,
            epsilon = 1e-10,
            max_relative = 1e-9
        ) {
            temp_hot_water_cumulative
        } else {
            let temp_hot_water_req_already = temp_hot_water(volume_req_already)?;
            (temp_hot_water_cumulative * volume_req_cumulative
                - temp_hot_water_req_already * volume_req_already)
                / volume_req
        };

        Ok(vec![(temp_hot_water_req, volume_req)])
    }

    /// Process hot water demand directly from dry core heat battery
    pub(crate) fn demand_hot_water(
        &self,
        usage_events: Option<&[WaterEventResult]>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let mut energy_demand = 0.0;
        let mut total_volume = 0.0;
        let mut weighted_cold_temp_sum = 0.0;

        if let Some(usage_events) = usage_events {
            for event in usage_events {
                if relative_eq!(event.volume_hot, 0.0, epsilon = 1e-10, max_relative = 1e-9) {
                    continue;
                }

                let hot_temp_list = self.get_temp_hot_water(event.volume_hot, None, simtime)?;
                let hot_temp = hot_temp_list.first().map(|(t, _v)| t);
                let hot_temp = match hot_temp {
                    Some(hot_temp) => *hot_temp,
                    None => bail!("hot temp list was unexpectedly empty"),
                };

                let list_temp_vol = self.cold_feed.draw_off_water(event.volume_hot, simtime)?;
                let cold_temp = calculate_volume_weighted_average_temperature(
                    list_temp_vol,
                    event.volume_hot.into(),
                    None,
                )?; // this validates the volume

                // Calculate energy needed to heat water
                energy_demand += water_demand_to_kwh(event.volume_hot, hot_temp, cold_temp);

                // Accumulate for weighted average cold water temperature
                total_volume += event.volume_hot;
                weighted_cold_temp_sum += cold_temp * event.volume_hot;
            }
        }

        // Calculate weighted average cold water temperature
        let cold_water_temp = if total_volume > 0.0 {
            weighted_cold_temp_sum / total_volume
        } else {
            // Fallback to sampling method if no events processed
            let cold_water_temp_vol = self.cold_feed.get_temp_cold_water(1.0, simtime)?;
            calculate_volume_weighted_average_temperature(cold_water_temp_vol, 1.0.into(), None)?
        };

        // Demand energy from heat battery
        self.heat_battery.demand_energy(
            self.service_name.as_str(),
            HeatingServiceType::DomesticHotWaterDirect,
            energy_demand,
            cold_water_temp,
            None,
            true,
            None,
            true.into(),
            simtime,
        )
    }
}

/// Wrapper for space heating service from dry core heat battery.
#[derive(Clone, Debug)]
pub(crate) struct HeatBatteryDryCoreServiceSpace {
    core_service: HeatBatteryDryCoreService,
    heat_battery: Arc<HeatBatteryDryCore>,
    service_name: ArcStr,
    control: Option<ControlSetPoint>,
}

impl HeatBatteryDryCoreServiceSpace {
    fn new(
        heat_battery: Arc<HeatBatteryDryCore>,
        service_name: &str,
        control: Option<ControlSetPoint>,
    ) -> Self {
        Self {
            core_service: HeatBatteryDryCoreService::new(control.clone().map(either::Right)),
            heat_battery,
            service_name: service_name.into(),
            control,
        }
    }

    pub(crate) fn temp_setpnt(&self, simtime: Timestep) -> Option<f64> {
        self.control.as_ref().and_then(|c| c.setpnt(simtime))
    }

    pub(crate) fn in_required_period(&self, simtime: Timestep) -> Option<bool> {
        self.control
            .as_ref()
            .and_then(|c| c.in_required_period(simtime))
    }

    /// Process space heating demand through dry core heat battery.
    pub(crate) fn demand_energy(
        &self,
        energy_demand: f64,
        temp_flow: f64,
        temp_return: f64,
        _time_start: Option<f64>,
        update_heat_source_state: Option<bool>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let update_heat_source_state = update_heat_source_state.unwrap_or(true);

        let service_on = self.core_service.is_on(simtime);
        if !service_on {
            return Ok(0.0);
        }

        self.heat_battery.demand_energy(
            self.service_name.as_str(),
            HeatingServiceType::Space,
            energy_demand,
            temp_return,
            temp_flow.into(),
            service_on,
            None,
            update_heat_source_state.into(),
            simtime,
        )
    }

    /// Calculate maximum energy output for space heating.
    pub(crate) fn energy_output_max(
        &self,
        temp_output: f64,
        _temp_return_feed: f64,
        time_start: Option<f64>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let time_start = time_start.unwrap_or(0.0);
        if !self.core_service.is_on(simtime) {
            return Ok(0.0);
        }

        self.heat_battery
            .energy_output_max(temp_output, time_start.into(), simtime)
    }
}

/// Struct to represent dry core heat batteries.
///
/// These batteries use electrical storage similar to ESH but provide
/// heating through water services (space heating via (e.g.) radiators and DHW).
#[derive(Debug)]
pub(crate) struct HeatBatteryDryCore {
    storage: Arc<RwLock<HeatStorageDryCore>>,
    energy_supply: Arc<RwLock<EnergySupply>>,
    energy_supply_connection: EnergySupplyConnection,
    energy_supply_connections: Arc<RwLock<IndexMap<ArcStr, EnergySupplyConnection>>>,
    fan_power: f64,
    power_instant: f64,
    power_circ_pump: f64,
    power_standby: f64,
    detailed_results: Option<Arc<RwLock<Vec<DetailedResult>>>>,
    service_results: Arc<RwLock<Vec<ServiceResult>>>,
    energy_delivered_by_service: Arc<RwLock<IndexMap<ArcStr, f64>>>,
    total_time_running_current_timestep: AtomicF64,
    pump_running_time_current_timestep: AtomicF64,
    flag_first_call: AtomicBool,
    battery_losses: AtomicF64,
    simulation_timestep: f64,
}

const ZONE_TEMP_INIT: f64 = 21.0;

impl HeatBatteryDryCore {
    pub(crate) fn new(
        heat_battery_input: &HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        n_units: Option<u32>,
        simulation_timestep: f64,
        output_detailed_results: Option<bool>,
    ) -> anyhow::Result<Arc<Self>> {
        let n_units = n_units.unwrap_or(1);
        let output_detailed_results = output_detailed_results.unwrap_or(false);
        let (
            pwr_in,
            storage_capacity,
            dry_core_min_output,
            dry_core_max_output,
            fan_power,
            rated_power_instant,
            state_of_charge_init,
            power_circ_pump,
            power_standby,
        ) = match heat_battery_input {
            HeatBattery::DryCore {
                pwr_in,
                heat_storage_capacity,
                dry_core_min_output,
                dry_core_max_output,
                fan_power,
                rated_power_instant,
                state_of_charge_init,
                electricity_circ_pump,
                electricity_standby,
                ..
            } => (
                pwr_in,
                heat_storage_capacity,
                dry_core_min_output,
                dry_core_max_output,
                fan_power,
                rated_power_instant,
                state_of_charge_init,
                electricity_circ_pump,
                electricity_standby,
            ),
            HeatBattery::Pcm { .. } => {
                unreachable!("HeatBatteryDryCore should only be used for dry core heat batteries")
            }
        };

        let storage = Arc::new(RwLock::new(HeatStorageDryCore::new(
            *pwr_in,
            *storage_capacity,
            n_units,
            charge_control,
            dry_core_min_output.clone(),
            dry_core_max_output.clone(),
            *state_of_charge_init,
        )?));
        // Cumulative energy delivered to each service over the whole calculation, in kWh
        // (across all units). Unlike __service_results this is never reset at timestep end; it
        // is read after the simulation to apportion the battery's charging energy between the
        // services it feeds in proportion to the output each received.
        let energy_delivered_by_service = Arc::new(RwLock::new(IndexMap::new()));

        let battery = Arc::new(Self {
            storage: storage.clone(),
            energy_supply,
            energy_supply_connection,
            energy_supply_connections: Arc::new(RwLock::new(IndexMap::new())),
            fan_power: *fan_power,
            power_instant: *rated_power_instant,
            power_circ_pump: *power_circ_pump,
            power_standby: *power_standby,
            detailed_results: output_detailed_results.then_some(Arc::new(RwLock::new(vec![]))),
            service_results: Arc::new(RwLock::new(Vec::new())),
            energy_delivered_by_service,
            total_time_running_current_timestep: Default::default(),
            pump_running_time_current_timestep: Default::default(),
            flag_first_call: AtomicBool::new(true),
            battery_losses: Default::default(),
            simulation_timestep,
        });

        storage.write().set_owner(battery.clone());

        Ok(battery)
    }

    fn create_service_connection(&self, service_name: &str) -> anyhow::Result<()> {
        if self
            .energy_supply_connections
            .read()
            .contains_key(service_name)
        {
            bail!("Service name already used: {service_name}");
        }

        self.energy_supply_connections.write().insert(
            service_name.into(),
            EnergySupply::connection(self.energy_supply.clone(), service_name)?,
        );

        Ok(())
    }

    /// Return a HeatBatteryDryCoreServiceWaterRegular object for DHW.
    pub(crate) fn create_service_hot_water_regular(
        battery: Arc<Self>,
        service_name: &str,
        control: CompositeRangeTimeControl,
    ) -> anyhow::Result<HeatBatteryDryCoreServiceWaterRegular> {
        battery.create_service_connection(service_name)?;

        Ok(HeatBatteryDryCoreServiceWaterRegular::new(
            battery.clone(),
            service_name.into(),
            control,
        ))
    }

    /// Return a HeatBatteryDryCoreServiceWaterDirect object and create an EnergySupplyConnection for it
    pub(crate) fn create_service_hot_water_direct(
        battery: Arc<Self>,
        service_name: &str,
        setpoint_temp: f64,
        cold_feed: WaterSupply,
    ) -> anyhow::Result<HeatBatteryDryCoreServiceWaterDirect> {
        battery.create_service_connection(service_name)?;

        Ok(HeatBatteryDryCoreServiceWaterDirect::new(
            battery.clone(),
            service_name,
            setpoint_temp,
            cold_feed,
        ))
    }

    /// Return a HeatBatteryDryCoreServiceSpace object for space heating.
    pub(crate) fn create_service_space_heating(
        battery: Arc<Self>,
        service_name: &str,
        control: Option<ControlSetPoint>,
    ) -> anyhow::Result<HeatBatteryDryCoreServiceSpace> {
        battery.create_service_connection(service_name)?;

        Ok(HeatBatteryDryCoreServiceSpace::new(
            battery.clone(),
            service_name,
            control,
        ))
    }

    /// Return the recoverable fraction of standing losses creditable as internal gains.
    ///
    /// Only the share of standing losses that reaches the heated space is
    /// returned, given by the thermal loss recovery factor f_sto_m
    /// (BS EN 15316-5:2017 Table B.3). This matches StorageTank, whose
    /// recoverable storage losses already carry f_sto_m, so centralised
    /// storage technologies are compared on a consistent basis. The remaining
    /// losses escape the dwelling.
    ///
    /// Returns:
    ///     Recoverable standing losses across all units, in kWh.
    pub(crate) fn get_battery_losses(&self) -> f64 {
        let battery_losses = self.battery_losses.load(Ordering::SeqCst)
            * self.n_units() as f64
            * THERMAL_CONSTANTS_F_STO_M;
        self.battery_losses.store(0.0, Ordering::SeqCst);
        battery_losses
    }

    fn n_units(&self) -> u32 {
        self.storage.read().n_units
    }

    /// Return cumulative energy delivered to each service over the calculation.
    ///
    /// A running total, accumulated across timesteps and never reset, of the energy the
    /// battery delivers to each service (keyed by energy supply connection name). It is read
    /// after the simulation to apportion the battery's charging energy — metered on a single
    /// connection rather than per service — between the services in proportion to the output
    /// each received.
    ///
    /// Returns:
    ///     Mapping of service connection name to cumulative delivered energy (kWh), across all
    ///     units.
    pub(crate) fn energy_delivered_by_service(&self) -> IndexMap<ArcStr, f64> {
        self.energy_delivered_by_service.read().clone()
    }

    fn time_available(&self, time_start: f64, timestep: f64) -> f64 {
        // Assumes that time spent on other services is evenly spread throughout
        // the timestep so the adjustment for start time below is a proportional
        // reduction of the overall time available, not simply a subtraction
        (timestep
            - self
                .total_time_running_current_timestep
                .load(Ordering::SeqCst))
            * (1.0 - time_start / timestep)
    }

    fn demand_energy(
        &self,
        service_name: &str,
        service_type: HeatingServiceType,
        energy_output_required: f64,
        temp_return_feed: f64,
        temp_output: Option<f64>,
        service_on: bool,
        time_start: Option<f64>,
        update_heat_source_state: Option<bool>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let time_start = time_start.unwrap_or(0.0);
        let update_heat_source_state = update_heat_source_state.unwrap_or(true);

        let timestep = simtime.step;
        let time_remaining = self.time_available(time_start, timestep);

        let energy_output_required = energy_output_required / self.n_units() as f64;
        let mut energy_instant = 0.;
        let mut energy_for_fan = 0.;
        let time_running_current_service = 0.;

        // Process energy demand from a specific service
        if !service_on
            || energy_output_required < 0.
            || relative_eq!(
                energy_output_required,
                0.0,
                epsilon = 1e-10,
                max_relative = 1e-9
            )
        {
            if update_heat_source_state {
                self.service_results.write().push(ServiceResult {
                    service_name: service_name.into(),
                    service_type,
                    service_on,
                    energy_output_required: energy_output_required * self.n_units() as f64,
                    temp_output,
                    temp_inlet: temp_return_feed,
                    time_running: 0.,
                    demand_unmet: self.storage.read().demand_unmet() * self.n_units() as f64,
                    energy_delivered_hb: 0.0,
                    energy_delivered_backup: 0.0,
                    energy_delivered_total: 0.0,
                    energy_charged_during_service: 0.0,
                    energy_for_fans: ResultParamValue::Number(0.0),
                    dry_core_soc: self.storage.read().state_of_charge(),
                    current_hb_power: ResultParamValue::Empty,
                    energy_lost: ResultParamValue::Number(0.0),
                });
            }
            return Ok(0.0);
        }

        let (energy_delivered_hb, energy_lost, energy_charged, time_running_current_service) =
            if time_remaining < 0.
                || relative_eq!(time_remaining, 0.0, epsilon = 1e-10, max_relative = 1e-9)
            {
                // No time left to run this service
                let energy_delivered_hb = 0.0;
                let energy_lost = 0.0;

                // Update demand tracking
                {
                    let storage = self.storage.read();
                    storage.set_demand_met(0.0);
                    storage.set_demand_unmet(energy_output_required)
                }

                (
                    energy_delivered_hb,
                    energy_lost,
                    0.0,
                    time_running_current_service,
                )
            } else {
                // Use the enhanced energy output method with loss tracking

                // First check maximum available energy
                let (q_released_max, time_used_max, energy_charged_max, final_soc, losses_max) =
                    self.storage.read().energy_output_with_losses(
                        OutputMode::Max,
                        time_remaining.into(),
                        None,
                        simtime,
                    )?;

                // For DHW direct, no charging during same timestep

                // Determine how to deliver the energy
                let (
                    energy_delivered_hb,
                    time_running_current_service,
                    energy_charged,
                    final_soc,
                    energy_lost,
                ) = if q_released_max > energy_output_required
                    || relative_eq!(
                        q_released_max,
                        energy_output_required,
                        epsilon = 1e-10,
                        max_relative = 1e-9
                    ) {
                    let (
                        energy_delivered_hb,
                        time_running_current_service,
                        energy_charged,
                        final_soc,
                        energy_lost,
                    ) = self.storage.read().energy_output_with_losses(
                        OutputMode::Max,
                        time_remaining.into(),
                        energy_output_required.into(),
                        simtime,
                    )?;
                    let energy_delivered_hb = energy_delivered_hb.min(energy_output_required);
                    (
                        energy_delivered_hb,
                        time_running_current_service,
                        energy_charged,
                        final_soc,
                        energy_lost,
                    )
                } else {
                    // Not enough energy in storage - deliver what we can
                    let energy_delivered_hb = q_released_max;
                    let mut time_running_current_service = time_used_max;
                    let energy_charged = energy_charged_max;
                    let energy_lost = losses_max;

                    // Top up with instant heater if available
                    if self.power_instant != 0.0 {
                        energy_instant = (energy_output_required - energy_delivered_hb)
                            .min(self.power_instant * time_remaining);
                        let time_instant = energy_instant / self.power_instant;
                        time_running_current_service += time_instant;
                        time_running_current_service =
                            time_running_current_service.min(time_remaining);
                    }

                    (
                        energy_delivered_hb,
                        time_running_current_service,
                        energy_charged,
                        final_soc,
                        energy_lost,
                    )
                };

                // The losses are now accurately integrated during the service delivery
                self.battery_losses.fetch_add(energy_lost, Ordering::SeqCst);

                {
                    let storage = self.storage.read();

                    // Update state of charge (the ODE has already integrated everything accurately)
                    storage.set_state_of_charge(final_soc);

                    // Update demand tracking
                    storage.set_demand_met(energy_delivered_hb + energy_instant);
                    storage.set_demand_unmet(
                        0.0f64.max(energy_output_required - energy_delivered_hb - energy_instant),
                    );
                }

                // Calculate fan energy
                energy_for_fan = convert_to_kwh(self.fan_power, time_running_current_service);

                // (from Python) Add energy for fan to internal gains or core or service... TBD

                if update_heat_source_state {
                    // Track time running
                    self.total_time_running_current_timestep
                        .fetch_add(time_running_current_service, Ordering::SeqCst);

                    // Track pump running time (only for regular DHW and space heating)
                    // Direct DHW services don't use circulation pumps
                    match service_type {
                        HeatingServiceType::DomesticHotWaterRegular | HeatingServiceType::Space => {
                            self.pump_running_time_current_timestep
                                .fetch_add(time_running_current_service, Ordering::SeqCst);
                        }
                        HeatingServiceType::DomesticHotWaterDirect => (), // Direct DHW doesn't use circulation pump
                        _ => bail!("Unexpected service type: {service_type}"),
                    }
                }

                (
                    energy_delivered_hb,
                    energy_lost,
                    energy_charged,
                    time_running_current_service,
                )
            };

        if update_heat_source_state {
            // Log the energy charged, fan energy, and total energy delivered
            self.energy_supply_connection.demand_energy(
                self.n_units() as f64 * (energy_charged + energy_instant + energy_for_fan),
                simtime.index,
            )?;

            let current_hb_power = if time_running_current_service > 0. {
                energy_delivered_hb * SECONDS_PER_HOUR as f64 / time_running_current_service
            } else {
                0.
            };

            // Record service results with accurate loss tracking
            let n_units: f64 = self.n_units() as f64;
            self.service_results.write().push(ServiceResult {
                service_name: service_name.into(),
                service_type,
                service_on,
                energy_output_required: energy_output_required * n_units,
                temp_output,
                temp_inlet: temp_return_feed,
                time_running: time_running_current_service,
                demand_unmet: self.storage.read().demand_unmet() * n_units,
                energy_delivered_hb: energy_delivered_hb * n_units,
                energy_delivered_backup: energy_instant * n_units,
                energy_delivered_total: (energy_delivered_hb + energy_instant) * n_units,
                energy_charged_during_service: energy_charged * n_units,
                energy_for_fans: (energy_for_fan * n_units).into(),
                dry_core_soc: self.storage.read().state_of_charge(),
                current_hb_power: (current_hb_power * n_units).into(),
                energy_lost: (energy_lost * n_units).into(),
            });
        }

        Ok((energy_delivered_hb + energy_instant) * self.n_units() as f64)
    }

    /// Calculate maximum temperature that can be delivered based on SOC and inlet conditions.
    ///
    /// This method calculates the maximum outlet temperature achievable based on:
    //
    //  Args:
    //    * `inlet_temp`      -- Inlet water temperature (°C)
    //    * `volume`          -- Volume of DHW required (l)
    //    * `setpoint_temp`   -- temperature of hot water to be provided (°C)
    //  Returns:
    //    Maximum outlet temperature achievable (°C)
    fn calculate_max_deliverable_temp(
        &self,
        inlet_temp: f64,
        volume: f64,
        setpoint_temp: f64,
    ) -> f64 {
        // Get maximum power output at current SOC using the accessor method
        let max_power_kw = {
            let storage = self.storage.read();
            storage.power_max_func(storage.state_of_charge())
        };

        let flow_rate_kg_per_s = volume / self.simulation_timestep * WATER.density();

        // Calculate maximum temperature rise using heat transfer equation
        // Q = ṁ × c_p × ΔT
        // Rearranged: ΔT = Q / (ṁ × c_p)
        // Note: specific_heat_capacity_kWh() gives kWh/(kg·K), multiply by 3600 to get kJ/(kg·K)
        let max_outlet_temp = if flow_rate_kg_per_s > 0. {
            let specific_heat_kj_per_kg_k =
                WATER.specific_heat_capacity_kwh() * KILOJOULES_PER_KILOWATT_HOUR as f64;
            let max_temp_rise = max_power_kw
                / (flow_rate_kg_per_s * specific_heat_kj_per_kg_k / WATTS_PER_KILOWATT as f64);
            inlet_temp + max_temp_rise
        } else {
            // No flow means no heat transfer possible
            inlet_temp
        };

        // Cap at maximum design temperature to prevent unrealistic values
        // and ensure system safety limits are respected
        max_outlet_temp.min(setpoint_temp)
    }

    fn energy_output_with_losses(
        &self,
        mode: OutputMode,
        time_remaining: Option<f64>,
        target_energy: Option<f64>,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64, f64, f64, f64)> {
        self.storage
            .read()
            .energy_output_with_losses(mode, time_remaining, target_energy, timestep)
    }

    fn energy_output(
        &self,
        mode: OutputMode,
        time_remaining: Option<f64>,
        target_energy: Option<f64>,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64, f64, f64)> {
        self.storage
            .read()
            .energy_output(mode, time_remaining, target_energy, timestep)
    }

    /// Calculate maximum energy output for current SOC and temperature requirements.
    ///
    /// Args:
    ///   * `temp_output`: Required output temperature (°C)
    ///   * `time_start`: Start time within timestep (unused currently)
    ///
    /// Returns:
    ///   Maximum energy output (kWh)
    fn energy_output_max(
        &self,
        _temp_output: f64,
        time_start: Option<f64>,
        timestep: Timestep,
    ) -> anyhow::Result<f64> {
        let time_start = time_start.unwrap_or(0.0);

        let step_in_hours = self.simulation_timestep;
        let time_remaining = self.time_available(time_start, step_in_hours);

        // # Report the energy net of the standing (MIN-output) loss, using the same
        // Report the energy net of the standing (MIN-output) loss, using the same
        // delivery calculation as __demand_energy. The MAX power curve includes the
        // case loss that leaves the core regardless, so integrating it gross would
        // overstate the deliverable ceiling that __demand_energy can ever reach.
        let (q_released_max, _, _, _, _) = self.storage.read().energy_output_with_losses(
            OutputMode::Max,
            time_remaining.into(),
            None,
            timestep,
        )?;

        let energy_instant = if self.power_instant != 0.0 {
            self.power_instant * time_remaining
        } else {
            0.0
        };

        // Can only provide energy if we can achieve the required output temperature
        Ok((q_released_max + energy_instant) * self.n_units() as f64)
    }

    fn get_temp_hot_water(&self, inlet_temp: f64, volume: f64, setpoint_temp: f64) -> f64 {
        self.calculate_max_deliverable_temp(inlet_temp, volume, setpoint_temp)
    }

    /// Calculations to be done at the end of each timestep.
    pub(crate) fn timestep_end(&self, simtime: Timestep) -> anyhow::Result<()> {
        let timestep = simtime.step;
        let total_time_running_current_timestep = self
            .total_time_running_current_timestep
            .load(Ordering::SeqCst);
        let time_remaining = timestep - total_time_running_current_timestep;

        // Calculate auxiliary energy
        let mut energy_aux = self
            .pump_running_time_current_timestep
            .load(Ordering::SeqCst)
            * self.power_circ_pump;
        energy_aux += self.power_standby * time_remaining;
        self.energy_supply_connection
            .demand_energy(energy_aux, simtime.index)?;

        let (energy_charged, final_losses) = if time_remaining > 0. {
            let (_, _, energy_charged, final_soc, final_losses) = self
                .storage
                .read()
                .energy_output_with_losses(OutputMode::Min, time_remaining.into(), None, simtime)?;
            self.energy_supply_connection
                .demand_energy(energy_charged * self.n_units() as f64, simtime.index)?;
            self.set_state_of_charge(final_soc);
            (energy_charged, final_losses)
        } else {
            (0., 0.)
        };

        self.battery_losses
            .fetch_add(final_losses, Ordering::SeqCst);

        // save detailed results if required
        if let Some(detailed_results) = self.detailed_results.as_ref() {
            let n_units: f64 = self.n_units() as f64;
            detailed_results.write().push(DetailedResult {
                timestep: simtime.index,
                services: self.service_results.read().clone(),
                soc: self.storage.read().state_of_charge(),
                energy_aux: energy_aux * n_units,
                non_service_energy_lost: final_losses * n_units,
                non_service_charge: energy_charged * n_units,
            });
        }

        // Accumulate the energy delivered to each service this timestep into the running total
        // before __service_results is reset, so the per-service delivery survives for the
        // post-simulation charging-energy apportionment.
        for result in self.service_results.read().iter() {
            *self
                .energy_delivered_by_service
                .write()
                .entry(result.service_name.clone())
                .or_insert(0.0) += result.energy_delivered_total;
        }

        self.total_time_running_current_timestep
            .store(0.0, Ordering::SeqCst);
        self.pump_running_time_current_timestep
            .store(0.0, Ordering::SeqCst);
        self.service_results.write().clear();
        self.flag_first_call.store(true, Ordering::SeqCst);

        Ok(())
    }

    /// Output detailed results of heat battery calculation.
    pub(crate) fn output_detailed_results(&self) -> (ResultsPerTimestep, ResultsAnnual) {
        let mut results_per_timestep: ResultsPerTimestep =
            [("auxiliary".into(), Default::default())].into();
        // Report auxiliary parameters (not specific to a service)
        for (parameter, param_unit, _) in AUX_PARAMETERS {
            let auxiliary_results = results_per_timestep["auxiliary"]
                .entry((parameter.into(), param_unit.map(Into::into)))
                .or_default();
            if let Some(detailed_results) =
                self.detailed_results.as_ref().map(|results| results.read())
            {
                for timestep_data in detailed_results.iter() {
                    // For dry core, auxiliary data is stored directly in the timestep map
                    // NB. unlike assumption written out in Python, energy_aux is expected to be available
                    let result = timestep_data.param(parameter);
                    auxiliary_results.push(result);
                }
            }
        }

        // For each service, report required output parameters
        let service_names: Vec<ArcStr> = self
            .energy_supply_connections
            .read()
            .keys()
            .map(|x| x.to_string().into())
            .collect();
        for service_name in service_names.iter() {
            results_per_timestep.insert(service_name.clone(), Default::default());
            // Look up each required parameter
            for (parameter, param_unit, _) in OUTPUT_PARAMETERS {
                let param_results_per_timestep = results_per_timestep[service_name]
                    .entry((parameter.into(), param_unit.map(Into::into)))
                    .or_default();
                // Look up value of required parameter in each timestep
                if let Some(detailed_results) =
                    self.detailed_results.as_ref().map(|results| results.read())
                {
                    for timestep_data in detailed_results.iter() {
                        let services_list = &timestep_data.services;
                        let service_data = services_list
                            .iter()
                            .find(|service| service.service_name.as_str() == service_name);
                        let result = if let Some(service_data) = service_data {
                            service_data.param(parameter)
                        } else {
                            // Default value if parameter not found
                            match param_unit {
                                Some(_) => ResultParamValue::from(0.0),
                                None => ResultParamValue::Empty,
                            }
                        };
                        param_results_per_timestep.push(result);
                    }
                }
            }
        }

        let mut results_annual: ResultsAnnual = [
            (
                "Overall".into(),
                OUTPUT_PARAMETERS
                    .into_iter()
                    .filter_map(|(parameter, param_unit, incl_in_annual)| {
                        incl_in_annual.then_some((
                            (parameter.into(), param_unit.map(Into::into)),
                            0.0f64.into(),
                        ))
                    })
                    .collect(),
            ),
            ("auxiliary".into(), Default::default()),
        ]
        .into();

        // Report auxiliary parameters (not specific to a service)
        if let Some(auxiliary_results_annual) = results_annual.get_mut("auxiliary") {
            let auxiliary_results_per_timestep = &results_per_timestep["auxiliary"];
            for (parameter, param_unit, incl_in_annual) in AUX_PARAMETERS {
                if incl_in_annual {
                    auxiliary_results_annual.insert(
                        (parameter.into(), param_unit.map(Into::into)),
                        ResultParamValue::from(
                            auxiliary_results_per_timestep
                                [&(parameter.into(), param_unit.map(Into::into))]
                                .iter()
                                .map(ResultParamValue::as_f64)
                                .sum_with_accumulator::<Sum2<_>>(),
                        ),
                    );
                }
            }
        }

        // For each service, report required output parameters
        for service_name in service_names {
            results_annual.insert(service_name.clone(), Default::default());
            for (parameter, param_unit, incl_in_annual) in OUTPUT_PARAMETERS {
                if incl_in_annual {
                    let parameter_annual_total = ResultParamValue::from(
                        results_per_timestep[&service_name]
                            [&(parameter.into(), param_unit.map(Into::into))]
                            .iter()
                            .map(ResultParamValue::as_f64)
                            .sum_with_accumulator::<Sum2<_>>(),
                    );

                    results_annual[&service_name].insert(
                        (parameter.into(), param_unit.map(Into::into)),
                        parameter_annual_total.clone(),
                    );
                    *results_annual["Overall"]
                        .entry((parameter.into(), param_unit.map(Into::into)))
                        .or_insert(ResultParamValue::Number(0.)) += parameter_annual_total;
                }
            }
        }

        (results_per_timestep, results_annual)
    }

    pub(crate) fn set_state_of_charge(&self, state_of_charge: f64) {
        self.storage.read().set_state_of_charge(state_of_charge);
    }

    pub(crate) fn state_of_charge(&self) -> f64 {
        self.storage.read().state_of_charge()
    }

    #[cfg(test)]
    pub(crate) fn get_storage_capacity(&self) -> f64 {
        self.storage.read().storage_capacity
    }

    #[cfg(test)]
    pub(crate) fn get_pwr_in(&self) -> f64 {
        self.storage.read().pwr_in
    }

    #[cfg(test)]
    pub(crate) fn get_demand_met(&self) -> f64 {
        self.storage.read().demand_met()
    }

    #[cfg(test)]
    pub(crate) fn get_demand_unmet(&self) -> f64 {
        self.storage.read().demand_unmet()
    }

    #[cfg(test)]
    pub(crate) fn set_detailed_results(&self, new_results: Vec<DetailedResult>) {
        if let Some(detailed_results) = self.detailed_results.as_ref() {
            *detailed_results.write() = new_results;
        }
    }
}

impl HeatBatteryDryCoreCommonBehaviour for HeatBatteryDryCore {
    fn get_temp_for_charge_control(&self) -> Option<f64> {
        // For heat batteries, return None as they don't have direct zone temperature sensing
        None
    }

    fn get_zone_setpoint(&self) -> f64 {
        ZONE_TEMP_INIT
    }
}

pub(super) fn convert_to_kwh(power_in_watts: f64, time_in_hours: f64) -> f64 {
    power_in_watts / WATTS_PER_KILOWATT as f64 * time_in_hours
}

#[derive(Debug, Clone)]
struct ServiceResult {
    service_name: ArcStr,
    service_type: HeatingServiceType,
    service_on: bool,
    energy_output_required: f64,
    temp_output: Option<f64>,
    temp_inlet: f64,
    time_running: f64,
    demand_unmet: f64,
    energy_delivered_hb: f64,
    energy_delivered_backup: f64,
    energy_delivered_total: f64,
    energy_charged_during_service: f64,
    energy_for_fans: ResultParamValue,
    dry_core_soc: f64,
    current_hb_power: ResultParamValue,
    energy_lost: ResultParamValue,
}

impl ServiceResult {
    fn param(&self, param: &str) -> ResultParamValue {
        match param {
            "service_name" => ResultParamValue::from(self.service_name.clone()),
            "service_type" => ResultParamValue::String(self.service_type.into()),
            "service_on" => self.service_on.into(),
            "energy_output_required" => self.energy_output_required.into(),
            "temp_output" => self.temp_output.into(),
            "temp_inlet" => self.temp_inlet.into(),
            "time_running" => self.time_running.into(),
            "unmet_demand" => self.demand_unmet.into(),
            "energy_delivered_HB" => self.energy_delivered_hb.into(),
            "energy_delivered_backup" => self.energy_delivered_backup.into(),
            "energy_delivered_total" => self.energy_delivered_total.into(),
            "energy_charged_during_service" => self.energy_charged_during_service.into(),
            "energy_for_fans" => self.energy_for_fans.clone(),
            "dry_core_soc" => self.dry_core_soc.into(),
            "current_hb_power" => self.current_hb_power.clone(),
            "energy_lost" => self.energy_lost.clone(),
            _ => panic!("Parameter {param} not recognised"),
        }
    }
}

const OUTPUT_PARAMETERS: [(&str, Option<&str>, bool); 16] = [
    ("service_name", None, false),
    ("service_type", None, false),
    ("service_on", None, false),
    ("energy_output_required", Some("kWh"), true),
    ("temp_output", Some("degC"), false),
    ("temp_inlet", Some("degC"), false),
    ("time_running", Some("secs"), true),
    ("unmet_demand", Some("kWh"), true),
    ("energy_delivered_HB", Some("kWh"), true),
    ("energy_delivered_backup", Some("kWh"), true),
    ("energy_delivered_total", Some("kWh"), true),
    ("energy_charged_during_service", Some("kWh"), true),
    ("energy_for_fans", Some("kWh"), true),
    ("dry_core_soc", Some("ratio"), false),
    ("current_hb_power", Some("kW"), false),
    ("energy_lost", Some("kWh"), true),
];

const AUX_PARAMETERS: [(&str, Option<&str>, bool); 4] = [
    ("energy_aux", Some("kWh"), true),
    ("soc", Some("ratio"), false),
    ("non_service_energy_lost", Some("kWh"), true),
    ("non_service_charge", Some("kWh"), true),
];

#[derive(Debug)]
pub(crate) struct DetailedResult {
    timestep: usize,
    services: Vec<ServiceResult>,
    soc: f64,
    energy_aux: f64,
    non_service_energy_lost: f64,
    non_service_charge: f64,
}

impl DetailedResult {
    fn param(&self, param: &str) -> ResultParamValue {
        match param {
            "energy_aux" => self.energy_aux.into(),
            "soc" => self.soc.into(),
            "non_service_energy_lost" => self.non_service_energy_lost.into(),
            "non_service_charge" => self.non_service_charge.into(),
            _ => panic!("Parameter {param} not recognised"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::common::{MockWaterSupply, VaryingTempWaterSupply};
    use crate::core::controls::time_control::{
        ChargeControl, CombinationTimeControl, Control, MockControl, RangeTimeControl,
        SetpointTimeControl,
    };
    use crate::core::energy_supply::energy_supply::EnergySupplyBuilder;
    use crate::core::external_conditions::{DaylightSavingsConfig, ExternalConditions};
    use crate::core::simulation_time::SimulationTime;
    use crate::core::water_heat_demand::misc::WaterEventResultType;
    use crate::corpus::external_air_temp_with_offset_fn;
    use crate::input::{ExternalSensor, ExternalSensorCorrelation, FuelType};
    use approx::assert_relative_eq;
    use rstest::*;
    use serde_json::json;

    #[fixture]
    fn simulation_time() -> SimulationTime {
        SimulationTime::new(0., 5., 1.)
    }

    #[fixture]
    fn schedule() -> Vec<bool> {
        vec![true; 24]
    }

    #[fixture]
    fn external_conditions(simulation_time: SimulationTime) -> Arc<ExternalConditions> {
        ExternalConditions::new(
            &simulation_time.iter(),
            vec![15.0; 24],
            vec![4.0; 24],
            vec![180.; 24].into_iter().map(Into::into).collect(),
            vec![100.; 24],
            vec![200.; 24],
            vec![0.2; 24],
            51.5,
            -0.1,
            0,
            0,
            0.into(),
            1.,
            1.into(),
            DaylightSavingsConfig::NotApplicable.into(),
            false,
            false,
            None,
            None,
        )
        .unwrap()
        .into()
    }

    #[fixture]
    fn external_sensor() -> ExternalSensor {
        ExternalSensor {
            correlation: vec![
                ExternalSensorCorrelation {
                    temperature: 0.0,
                    max_charge: 1.0,
                },
                ExternalSensorCorrelation {
                    temperature: 10.0,
                    max_charge: 0.9,
                },
                ExternalSensorCorrelation {
                    temperature: 18.0,
                    max_charge: 0.5,
                },
            ],
        }
    }

    #[fixture]
    fn charge_control(
        schedule: Vec<bool>,
        simulation_time: SimulationTime,
        external_conditions: Arc<ExternalConditions>,
        external_sensor: ExternalSensor,
    ) -> Arc<ChargeControl> {
        ChargeControl::new(
            ControlLogicType::HeatBattery,
            schedule,
            &simulation_time.iter(),
            0,
            1.,
            vec![Some(1.0), Some(1.8)],
            Some(22.),
            None,
            external_air_temp_with_offset_fn(external_conditions).into(),
            external_sensor.into(),
            None,
            Default::default(),
        )
        .unwrap()
        .into()
    }

    #[fixture]
    fn charge_control_target_0(
        schedule: Vec<bool>,
        simulation_time: SimulationTime,
        external_conditions: Arc<ExternalConditions>,
        external_sensor: ExternalSensor,
    ) -> Arc<ChargeControl> {
        ChargeControl::new(
            ControlLogicType::HeatBattery,
            schedule,
            &simulation_time.iter(),
            0,
            1.,
            vec![Some(0.0), Some(0.0)],
            Some(22.),
            None,
            external_air_temp_with_offset_fn(external_conditions).into(),
            external_sensor.into(),
            None,
            Default::default(),
        )
        .unwrap()
        .into()
    }

    #[fixture]
    fn energy_supply(simulation_time: SimulationTime) -> Arc<RwLock<EnergySupply>> {
        Arc::new(RwLock::new(
            EnergySupplyBuilder::new(FuelType::Electricity, simulation_time.iter().total_steps())
                .build()
                .unwrap(),
        ))
    }

    #[fixture]
    fn energy_supply_connection(
        energy_supply: Arc<RwLock<EnergySupply>>,
    ) -> EnergySupplyConnection {
        EnergySupply::connection(energy_supply, "heat_battery").unwrap()
    }

    #[fixture]
    fn original_setpoint_temp_water() -> f64 {
        70.
    }

    #[fixture]
    fn heat_battery_input() -> HeatBattery {
        HeatBattery::DryCore {
            control_charge: Default::default(),
            energy_supply: "heat_battery".into(),
            electricity_circ_pump: 0.05,
            electricity_standby: 0.02,
            pwr_in: 3.0,
            state_of_charge_init: 0.0,
            rated_power_instant: 2.0,
            heat_storage_capacity: 12.0,
            number_of_units: 1,
            dry_core_min_output: vec![[0.0, 0.0], [0.5, 0.03], [1.0, 0.06]],
            dry_core_max_output: vec![[0.0, 0.0], [0.5, 2.0], [1.0, 4.0]],
            fan_power: 0.02,
        }
    }

    #[fixture]
    fn heat_battery_input_without_instant_backup() -> HeatBattery {
        HeatBattery::DryCore {
            control_charge: Default::default(),
            energy_supply: "heat_battery".into(),
            electricity_circ_pump: 0.05,
            electricity_standby: 0.02,
            pwr_in: 3.0,
            state_of_charge_init: 0.0,
            rated_power_instant: 0.0,
            heat_storage_capacity: 12.0,
            number_of_units: 1,
            dry_core_min_output: vec![[0.0, 0.0], [0.5, 0.03], [1.0, 0.06]],
            dry_core_max_output: vec![[0.0, 0.0], [0.5, 2.0], [1.0, 4.0]],
            fan_power: 0.02,
        }
    }

    #[fixture]
    fn heat_battery(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) -> Arc<HeatBatteryDryCore> {
        let n_units: u32 = match heat_battery_input {
            HeatBattery::DryCore {
                number_of_units, ..
            } => number_of_units as u32,
            _ => unreachable!(),
        };
        let battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            n_units.into(),
            simulation_time.step,
            true.into(),
        )
        .unwrap();

        battery.set_state_of_charge(0.7);

        battery
    }

    #[fixture]
    fn heat_battery_without_instant_backup(
        heat_battery_input_without_instant_backup: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) -> Arc<HeatBatteryDryCore> {
        let n_units: u32 = match heat_battery_input_without_instant_backup {
            HeatBattery::DryCore {
                number_of_units, ..
            } => number_of_units as u32,
            _ => unreachable!(),
        };

        HeatBatteryDryCore::new(
            &heat_battery_input_without_instant_backup,
            charge_control,
            energy_supply,
            energy_supply_connection,
            n_units.into(),
            simulation_time.step,
            true.into(),
        )
        .unwrap()
    }

    fn mock_cold_feed(temperature: Option<f64>) -> WaterSupply {
        WaterSupply::Mock(MockWaterSupply::new(temperature.unwrap_or(10.)))
    }

    #[fixture]
    fn mock_control_dhw() -> Arc<SetpointTimeControl> {
        SetpointTimeControl::new(
            vec![Some(40.), Some(40.), Some(40.), Some(40.), Some(40.)],
            0,
            1.0,
            None,
            None,
            0.,
            None,
        )
        .into()
    }

    #[fixture]
    fn mock_control_dhw_off() -> Arc<SetpointTimeControl> {
        SetpointTimeControl::new(
            vec![None, None, None, None, None],
            0,
            1.0,
            None,
            None,
            0.,
            None,
        )
        .into()
    }

    #[fixture]
    fn mock_control_space() -> Arc<SetpointTimeControl> {
        SetpointTimeControl::new(
            vec![Some(21.), Some(21.), Some(21.)],
            0,
            1.,
            None,
            None,
            1.,
            None,
        )
        .into()
    }

    #[fixture]
    fn default_control_max(simulation_time: SimulationTime) -> Arc<SetpointTimeControl> {
        SetpointTimeControl::new(
            vec![Some(65.), Some(66.), Some(66.), Some(66.), Some(66.)],
            0,
            0.0,
            None,
            None,
            simulation_time.step,
            None,
        )
        .into()
    }

    // redundant to port Python tests for abstract methods

    #[rstest]
    fn heat_battery_initialization(heat_battery: Arc<HeatBatteryDryCore>) {
        assert_eq!(heat_battery.state_of_charge(), 0.7);
        assert_eq!(heat_battery.get_storage_capacity(), 12.0);
        assert_eq!(heat_battery.get_pwr_in(), 3.0);
        assert!(heat_battery.detailed_results.is_some());
    }

    #[rstest]
    fn test_create_service_hot_water_regular(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_dhw_off: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let control_min = Arc::new(SetpointTimeControl::new(
            vec![Some(45.), Some(46.), Some(46.), Some(46.), Some(46.)],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        ));
        let control_max: Arc<SetpointTimeControl> = Arc::new(SetpointTimeControl::new(
            vec![Some(65.), Some(66.), Some(66.), Some(66.), Some(66.)],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        ));
        let service = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery.clone(),
            "dhw_service",
            CompositeRangeTimeControl::MinMax {
                control_min: control_min.clone().into(),
                control_max: control_max.clone().into(),
            },
        )
        .unwrap();

        let simtime = simulation_time.iter().current_iteration();

        assert_eq!(service.service_name, "dhw_service");
        let (setpntmin, setpntmax): (Option<f64>, Option<f64>) = service.setpnt(simtime);
        assert_eq!(setpntmin.unwrap(), 45.);
        assert_eq!(setpntmax.unwrap(), 65.);
        // energy_output_max reports the net deliverable ceiling (after the standing
        // loss that leaves the core regardless), matching what demand_energy delivers
        // when given that demand.
        assert_relative_eq!(
            service.energy_output_max(55., 34., simtime, None).unwrap(),
            4.787470041454905
        );
        assert_relative_eq!(
            service
                .demand_energy(4.787470041454905, Some(55.), 34., None, simtime, None)
                .unwrap(),
            4.787470041454905
        );

        let service1 = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery,
            "dhw_service1",
            CompositeRangeTimeControl::MinMax {
                control_min: mock_control_dhw_off.into(),
                control_max: control_max.into(),
            },
        )
        .unwrap();
        // Demand energy
        assert_eq!(
            service1.energy_output_max(55., 34., simtime, None).unwrap(),
            0.0
        );
        assert_eq!(
            service1
                .demand_energy(100., Some(55.), 34., None, simtime, None)
                .unwrap(),
            0.0
        );
    }

    #[rstest]
    /// energy_output_max is the net deliverable ceiling demand_energy reaches.
    ///
    /// Both report energy delivered to the store net of the standing (case) loss,
    /// so for an identical battery state they must agree when demand_energy is given
    /// effectively unlimited demand. energy_output_max leaves the state of charge
    /// unchanged, so calling it first does not disturb the demand_energy comparison.
    /// A battery with no instant backup isolates the heat-store discharge.
    fn test_energy_output_max_matches_demand_energy_ceiling(
        heat_battery_without_instant_backup: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        heat_battery_without_instant_backup.set_state_of_charge(0.7);
        let control_min = Arc::new(SetpointTimeControl::new(
            vec![Some(45.), Some(46.), Some(46.), Some(46.), Some(46.)],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        ));
        let control_max = Arc::new(SetpointTimeControl::new(
            vec![Some(65.), Some(66.), Some(66.), Some(66.), Some(66.)],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        ));
        let service = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery_without_instant_backup,
            "dhw_ceiling",
            CompositeRangeTimeControl::MinMax {
                control_min: control_min.into(),
                control_max: control_max.into(),
            },
        )
        .unwrap();
        let simtime = simulation_time.iter().current_iteration();

        let energy_max = service.energy_output_max(55., 34., simtime, None).unwrap();
        let energy_delivered = service
            .demand_energy(1.0e6, Some(55.), 34., Some(false), simtime, None)
            .unwrap();

        assert_relative_eq!(energy_max, 2.787470041454905);
        assert_relative_eq!(energy_max, energy_delivered);
    }

    #[rstest]
    /// Test that an off control is bypassed when ignore_standard_ctrl is True.
    ///
    /// The storage tank's charging deadband authorises heating, so output must
    /// continue even though the minimum-setpoint control is off. The result matches
    /// the control-on case (net heat-store discharge 4.787470041454905 on the same
    /// fresh battery state), not the zero of the control-off case.
    fn test_dhw_control_off_bypassed_by_ignore_standard_ctrl(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_dhw_off: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let control_max = Arc::new(SetpointTimeControl::new(
            vec![Some(65.), Some(66.), Some(66.), Some(66.), Some(66.)],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        ));
        let service = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery,
            "dhw_bypass",
            CompositeRangeTimeControl::MinMax {
                control_min: mock_control_dhw_off.into(),
                control_max: control_max.into(),
            },
        )
        .unwrap();
        let simtime = simulation_time.iter().current_iteration();

        assert_relative_eq!(
            service
                .energy_output_max(55., 34., simtime, Some(true))
                .unwrap(),
            4.787470041454905
        );
        assert_relative_eq!(
            service
                .demand_energy(
                    4.787470041454905,
                    Some(55.),
                    34.,
                    Some(false),
                    simtime,
                    Some(true),
                )
                .unwrap(),
            4.787470041454905
        );
    }

    // skipping test_create_service_hot_water_regular_with_invalid_values as rust requires control to be passed

    #[rstest]
    /// Test creating DHW service
    fn test_create_service_hot_water_regular_with_range_time_control(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        let range_time_control = RangeTimeControl::new(
            vec![Some(45.), Some(46.), Some(46.), Some(46.), Some(46.)],
            vec![Some(65.), Some(66.), Some(66.), Some(66.), Some(66.)],
            simulation_time.step,
            0,
            1.,
            None,
        )
        .unwrap();
        let service = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery,
            "dhw_range",
            range_time_control.into(),
        )
        .unwrap();

        let (setpntmin, setpntmax) = service.setpnt(simulation_time.iter().current_iteration());
        assert_eq!(setpntmin, Some(45.));
        assert_eq!(setpntmax, Some(65.));
    }

    #[rstest]
    fn test_heat_battery_dhw_temperature_edge_case(
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        // Create a heat battery with very low power output capabilities
        let input = HeatBattery::DryCore {
            pwr_in: 0.5,
            heat_storage_capacity: 2.0,
            state_of_charge_init: 0.0,
            dry_core_min_output: vec![[0.0, 0.0], [0.5, 0.001], [1.0, 0.002]], // Very low power
            dry_core_max_output: vec![[0.0, 0.0], [0.5, 2.0], [1.0, 4.0]],     // Very low max power
            fan_power: 0.01,
            rated_power_instant: 0.0, // No instant backup
            energy_supply: "heat_battery".into(),
            number_of_units: 1,
            electricity_circ_pump: 0.01,
            electricity_standby: 0.01,
            control_charge: Default::default(),
        };

        let heat_battery = HeatBatteryDryCore::new(
            &input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            simulation_time.step,
            Some(true),
        )
        .unwrap();

        heat_battery.set_state_of_charge(1.);

        // Create control that requires high temperature
        let _control_min = Control::Mock(MockControl::new(Some(40.0), Some(true), Some(true)));
        let _control_max = Control::Mock(MockControl::new(
            Some(85.0), // High temperature requirement
            None,
            None,
        ));

        // cold feed temperature not relevant

        // Directly call the private __demand_energy method to ensure we hit the right code path
        // This bypasses the service wrapper and gives us more control
        let energy_delivered = heat_battery
            .demand_energy(
                "dhw_high_temp_test",
                HeatingServiceType::DomesticHotWaterRegular,
                2.0,       // Request 2 kWh
                10.0,      // Cold inlet temp
                Some(45.), // Required output temp (high)
                true,
                Some(0.),
                Some(true),
                simulation_time.iter().current_iteration(),
            )
            .unwrap();

        // Energy should be 0 because temperature requirement cannot be met
        // With such low max power (0.02 kW at SOC=0.3), the heat battery
        // cannot raise water temperature from 10°C to 85°C
        assert_eq!(energy_delivered, 2.);

        // Verify demand tracking was updated correctly
        assert_eq!(heat_battery.get_demand_met(), 2.0);
        assert_eq!(heat_battery.get_demand_unmet(), 0.0);
    }

    #[rstest]
    fn test_create_service_space_heating(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery,
            "space_service",
            Some(ControlSetPoint::SetpointTime(mock_control_space)),
        );

        assert!(service.is_ok());

        let service = service.unwrap();
        let simtime = simulation_time.iter().current_iteration();

        assert_eq!(service.service_name, "space_service");
        assert_eq!(service.temp_setpnt(simtime), Some(21.));
        assert!(service.in_required_period(simtime).unwrap());
    }

    #[rstest]
    /// Test that a space heating service reads its setpoint and required period
    /// through a CombinationTimeControl, as the other wet heat sources' services do
    fn test_create_service_space_heating_combination_control(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        let setpoint_schedule_lower = SetpointTimeControl::new(
            vec![Some(18.0); 5],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        );
        let setpoint_schedule_upper = SetpointTimeControl::new(
            vec![Some(21.0); 5],
            0,
            1.,
            None,
            None,
            simulation_time.step,
            None,
        );
        let control = CombinationTimeControl::new(
            serde_json::from_value(json!({
                "main": {"operation": "MAX", "controls": ["lower", "upper"]},
            }))
            .unwrap(),
            [
                (arcstr::literal!("lower"), setpoint_schedule_lower.into()),
                (arcstr::literal!("upper"), setpoint_schedule_upper.into()),
            ]
            .into(),
        )
        .unwrap();

        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery,
            "space_service",
            Some(control.into()),
        )
        .unwrap();

        let timestep = simulation_time.iter().next().unwrap();

        assert_eq!(service.temp_setpnt(timestep), Some(21.0));
        assert!(service.in_required_period(timestep).is_some_and(|x| x));
    }

    #[rstest]
    /// Test that a hot water service reads its minimum and maximum setpoints
    /// through CombinationTimeControls, as the other wet heat sources' services do
    fn test_create_service_hot_water_regular_combination_control(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        fn setpoint_schedule(temp: f64, simulation_timestep: f64) -> SetpointTimeControl {
            SetpointTimeControl::new(
                vec![Some(temp); 5],
                0,
                1.,
                None,
                None,
                simulation_timestep,
                None,
            )
        }

        let control_min = CombinationTimeControl::new(
            serde_json::from_value(
                json!({"main": {"operation": "MAX", "controls": ["low", "high"]}}),
            )
            .unwrap(),
            [
                (
                    arcstr::literal!("low"),
                    setpoint_schedule(45.0, simulation_time.step).into(),
                ),
                (
                    arcstr::literal!("high"),
                    setpoint_schedule(50.0, simulation_time.step).into(),
                ),
            ]
            .into(),
        )
        .unwrap();
        let control_max = CombinationTimeControl::new(
            serde_json::from_value(
                json!({"main": {"operation": "MIN", "controls": ["low", "high"]}}),
            )
            .unwrap(),
            [
                (
                    arcstr::literal!("low"),
                    setpoint_schedule(60.0, simulation_time.step).into(),
                ),
                (
                    arcstr::literal!("high"),
                    setpoint_schedule(65.0, simulation_time.step).into(),
                ),
            ]
            .into(),
        )
        .unwrap();

        let service = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery,
            "dhw_service",
            CompositeRangeTimeControl::MinMax {
                control_min: control_min.into(),
                control_max: control_max.into(),
            },
        )
        .unwrap();

        let timestep = simulation_time.iter().next().unwrap();

        // MAX of 45 and 50 for the minimum, MIN of 60 and 65 for the maximum
        assert_eq!(service.setpnt(timestep), (Some(50.0), Some(60.0)));
    }

    #[rstest]
    #[should_panic = "Service name already used"]
    fn test_duplicate_service_name_error(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_dhw: Arc<SetpointTimeControl>,
        default_control_max: Arc<SetpointTimeControl>,
        mock_control_space: Arc<SetpointTimeControl>,
    ) {
        // Create first service
        HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery.clone(),
            "test_service",
            CompositeRangeTimeControl::MinMax {
                control_min: mock_control_dhw.into(),
                control_max: default_control_max.into(),
            },
        )
        .unwrap();

        // Try to create another service with same name
        HeatBatteryDryCore::create_service_space_heating(
            heat_battery,
            "test_service",
            Some(ControlSetPoint::SetpointTime(mock_control_space)),
        )
        .unwrap();
    }

    #[rstest]
    fn test_dhw_service_demand_hot_water(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        let mock_cold_feed = mock_cold_feed(None);

        let service = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_complex",
            65.,
            mock_cold_feed,
        )
        .unwrap();

        // skipping check that same cold feed is used as not useful

        // Test with usage events
        let usage_events = vec![
            WaterEventResult {
                event_result_type: WaterEventResultType::Other,
                temperature_warm: 40.0,
                volume_warm: 50.0,
                volume_hot: 8.0,
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Other,
                temperature_warm: 35.0,
                volume_warm: 0.0,
                volume_hot: 0.0,
                event_duration: 0.,
            },
        ];

        // Set high SOC to ensure temperature can be met
        heat_battery.set_state_of_charge(0.9);

        let energy = service
            .demand_hot_water(
                Some(&usage_events),
                simulation_time.iter().current_iteration(),
            )
            .unwrap();

        assert_relative_eq!(energy, 0.511377777777777, epsilon = 1e-7);
    }

    #[rstest]
    fn test_dhw_service_demand_hot_water_fallback_path(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        let mock_cold_feed = mock_cold_feed(Some(15.));

        let service = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_fallback",
            65.,
            mock_cold_feed,
        )
        .unwrap();

        // Set reasonable SOC
        heat_battery.set_state_of_charge(0.5);

        // test with None usage_events (triggers fallback path)
        let energy = service
            .demand_hot_water(None, simulation_time.iter().current_iteration())
            .unwrap();

        // can't verify fallback method was called as mock is not spy

        // Should return 0 energy since no events processed
        assert_eq!(energy, 0.0);
    }

    #[rstest]
    fn test_space_service_demand_energy(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        mock_control_dhw_off: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        // Test normal demand
        let energy = service
            .demand_energy(
                2.,
                60.,
                40.,
                None,
                None,
                simulation_time.iter().current_iteration(),
            )
            .unwrap();

        assert!(energy > 0.);

        // Test with service off
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery,
            "space_service_2",
            Some(mock_control_dhw_off.into()),
        )
        .unwrap();

        let energy_off = service
            .demand_energy(
                2.,
                60.,
                40.,
                None,
                None,
                simulation_time.iter().current_iteration(),
            )
            .unwrap();

        assert_eq!(energy_off, 0.);
    }

    #[rstest]
    fn test_space_service_energy_output_max(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        mock_control_dhw_off: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        // Test normal operation
        let max_energy = service
            .energy_output_max(60., 40., None, simulation_time.iter().current_iteration())
            .unwrap();

        assert!(max_energy > 0.);

        // Test with service off
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery,
            "space_service_2",
            Some(mock_control_dhw_off.into()),
        )
        .unwrap();

        let max_energy_off = service
            .energy_output_max(60., 40., None, simulation_time.iter().current_iteration())
            .unwrap();

        assert_eq!(max_energy_off, 0.);
    }

    #[rstest]
    fn test_dhw_service_get_temp_hot_water(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
        original_setpoint_temp_water: f64,
    ) {
        let mock_cold_feed_temperature = 20.;
        let mock_cold_feed = mock_cold_feed(mock_cold_feed_temperature.into());

        let service = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_complex",
            65.,
            mock_cold_feed,
        )
        .unwrap();

        let hot_water_temp = service
            .get_temp_hot_water(20.0, None, simulation_time.iter().current_iteration())
            .unwrap()[0]
            .0;

        assert!(hot_water_temp > mock_cold_feed_temperature);
        assert!(hot_water_temp < original_setpoint_temp_water);

        let hot_water_temp = service
            .get_temp_hot_water(20.0, Some(10.), simulation_time.iter().current_iteration())
            .unwrap()[0]
            .0;
        assert!(hot_water_temp > mock_cold_feed_temperature);
        assert!(hot_water_temp < original_setpoint_temp_water);

        assert!(service
            .get_temp_hot_water(0.0, None, simulation_time.iter().current_iteration())
            .is_err());
    }

    // Skipping Python's test_heat_battery_direct_demand_energy_error as not relevant in the Rust

    #[rstest]
    /// The running per-service delivered total accumulates across timesteps and survives reset.
    ///
    /// energy_delivered_by_service() underpins the post-simulation charging-energy
    /// apportionment, so it must keep totalling per service even though `service_results` is
    /// cleared at the end of each timestep.
    fn test_energy_delivered_by_service(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        let control = ControlSetPoint::from(Arc::new(SetpointTimeControl::new(
            vec![Some(21.); 5],
            0,
            1.0,
            None,
            None,
            1.0,
            None,
        )));
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(control),
        )
        .unwrap();

        // No timestep has ended yet, so nothing has been accumulated.
        assert!(heat_battery.energy_delivered_by_service().is_empty());

        // Demand 1.0 kWh each timestep across the whole simulation, ending each timestep so the
        // running total must survive the per-timestep reset of service_results.
        for simtime in simulation_time.iter() {
            service
                .demand_energy(1.0, 60.0, 40.0, None, None, simtime)
                .unwrap();
            heat_battery.timestep_end(simtime).unwrap();
        }

        let delivered_by_service = heat_battery.energy_delivered_by_service();
        assert_eq!(delivered_by_service.len(), 1);
        assert_relative_eq!(
            *delivered_by_service
                .get("space_service")
                .expect("space service should have delivered energy"),
            5.0,
            epsilon = 1e-9
        );
    }

    #[rstest]
    fn test_timestep_end(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        service
            .demand_energy(
                1.,
                60.,
                0.,
                None,
                None,
                simulation_time.iter().current_iteration(),
            )
            .unwrap();

        heat_battery
            .timestep_end(simulation_time.iter().current_iteration())
            .unwrap();

        assert_eq!(
            heat_battery
                .total_time_running_current_timestep
                .load(Ordering::SeqCst),
            0.,
        );
        assert_eq!(heat_battery.service_results.read().len(), 0);
    }

    // TODO Skipping test_heat_battery_temperature_control as looks unfinished, check in later migrations (unchanged in 1.0.0a2) whether it can be migrated

    #[rstest]
    fn test_electric_charge_heat_battery(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        for t_it in simulation_time.iter() {
            let target_charge = heat_battery.storage.read().target_electric_charge(t_it);

            // Should be a valid charge value between 0 and 1
            assert!(target_charge >= 0.);
            assert!(target_charge <= 1.);
        }
    }

    #[rstest]
    fn test_heat_battery_with_instant_power(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        // The heat battery already has instant power configured
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        // Set low SOC and demand high energy
        heat_battery.set_state_of_charge(0.1);
        let energy = service
            .demand_energy(
                10.0,
                60.0,
                40.0,
                None,
                None,
                simulation_time.iter().current_iteration(),
            )
            .unwrap(); // High demand

        // Should get some energy even with low SOC due to instant backup
        assert!(energy > 0.);
    }

    #[rstest]
    fn test_heat_battery_without_instant_power(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        // The heat battery already has instant power configured
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        // Set low SOC and demand high energy
        heat_battery.set_state_of_charge(0.1);
        let energy = service
            .energy_output_max(50., 10., None, simulation_time.iter().current_iteration())
            .unwrap(); // High demand

        // Should get some energy even with low SOC due to instant backup
        assert!(energy > 0.);
    }

    #[rstest]
    fn test_output_detailed_results(
        heat_battery: Arc<HeatBatteryDryCore>,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let mock_cold_feed = mock_cold_feed(Some(10.));

        let dhw_service = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_complex",
            65.0,
            mock_cold_feed,
        )
        .unwrap();

        let space_service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        // Simulate a few timesteps

        // the variable hot_water_energy in the upstream Python is unnecessary as that parameter does not get used

        for (timestep_idx, t_it) in simulation_time.iter().enumerate() {
            if timestep_idx >= 3 {
                break;
            }

            // DHW demand
            let usage_events = [WaterEventResult {
                event_result_type: WaterEventResultType::Other,
                temperature_warm: 40.0,
                volume_warm: 30.0,
                volume_hot: 20.0,
                event_duration: 0.,
            }];
            let _dhw_energy = dhw_service
                .demand_hot_water(Some(&usage_events), t_it)
                .unwrap();

            // Space heating demand
            space_service
                .demand_energy(1.5, 55.0, 45.0, None, None, t_it)
                .unwrap();

            // End timestep
            heat_battery.timestep_end(t_it).unwrap();
        }

        let (results_per_timestep, results_annual) = heat_battery.output_detailed_results();

        // Check structure of results
        assert!(results_per_timestep.contains_key("auxiliary"));
        assert!(results_per_timestep.contains_key("dhw_complex"));
        assert!(results_per_timestep.contains_key("space_service"));

        // Check annual results
        assert!(results_annual.contains_key("Overall"));
        assert!(results_annual.contains_key("auxiliary"));
        assert!(results_annual.contains_key("dhw_complex"));
        assert!(results_annual.contains_key("space_service"));

        // unnecessary to check other test case from Python as parameters to output_detailed_results are not used
    }

    // test_output_detailed_results_without_all_aux_parameter_keys is unneeded as case it is testing is impossible in the Rust

    #[rstest]
    fn test_heat_battery_without_detailed_results(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
    ) {
        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        // Check that detailed results are None
        assert!(heat_battery.detailed_results.is_none());
    }

    #[rstest]
    fn test_multiple_units(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(3),
            1.0,
            Some(false),
        )
        .unwrap();

        heat_battery.calculate_max_deliverable_temp(5., 0.0, 65.0);

        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        // Energy output should scale with number of units
        let energy = service
            .demand_energy(
                2.0,
                60.0,
                40.0,
                None,
                None,
                simulation_time.iter().current_iteration(),
            )
            .unwrap();
        assert!(energy > 0.);
    }

    #[rstest]
    fn test_base_service_class_without_control(simulation_time: SimulationTime) {
        let base_service = HeatBatteryDryCoreService::new(None);

        // Should return true when no control
        assert!(base_service.is_on(simulation_time.iter().current_iteration()));
    }

    #[rstest]
    fn test_get_temp_for_charge_control(heat_battery: Arc<HeatBatteryDryCore>) {
        let temperature = heat_battery.get_temp_for_charge_control();
        assert!(temperature.is_none());
    }

    #[rstest]
    fn test_get_zone_setpoint(heat_battery: Arc<HeatBatteryDryCore>) {
        let setpoint = heat_battery.get_zone_setpoint();
        assert_eq!(setpoint, 21.);
    }

    // test_heat_battery_charge_with_nonpositive_energy_to_store,
    // test_heat_battery_charge_zero_heat_retention, and
    // test_heat_battery_charge_no_heat_retention_ratio
    // are tricksier to port
    // (as they call on ChargeControl's API (energy_to_store)) than is beneficial

    #[rstest]
    fn test_heat_battery_dry_core_service_off_conditions(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        let ctrl_off = Arc::new(SetpointTimeControl::new(
            vec![None; 24],
            0,
            1.0,
            None,
            None,
            1.0,
            None,
        ));

        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "test_space",
            Some(ctrl_off.into()),
        )
        .unwrap();

        // Test energy_output_max when service is off
        let result = service
            .energy_output_max(
                50.0,
                40.0,
                Some(0.0),
                simulation_time.iter().current_iteration(),
            )
            .unwrap();
        assert_eq!(result, 0.0);
    }

    #[rstest]
    fn test_heat_battery_dry_core_no_detailed_results(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        // Run through timestep - no parameters
        heat_battery
            .timestep_end(simulation_time.iter().current_iteration())
            .unwrap();

        // Test that detailed results are None (internal attribute)
        assert!(heat_battery.detailed_results.is_none());
    }

    #[rstest]
    fn test_heat_battery_dry_core_water_service_edge_cases(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let mock_cold_feed = mock_cold_feed(Some(10.));

        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        // Create DHW service
        let service = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_complex",
            65.0, // High setpoint
            mock_cold_feed,
        )
        .unwrap();

        // Test edge cases

        // Test with zero volume request
        assert!(service
            .get_temp_hot_water(0.0, None, simulation_time.iter().current_iteration())
            .is_err());

        // Test with very small volume (close to zero but not exactly zero)
        let temperature_volume = service
            .get_temp_hot_water(0.0000001, None, simulation_time.iter().current_iteration())
            .unwrap();
        assert_eq!(temperature_volume.len(), 1);

        // Test with normal volume request - reset mock to return correct volume
        let temp_vol_list = service
            .get_temp_hot_water(10.0, None, simulation_time.iter().current_iteration())
            .unwrap();
        let (_temperature, volume) = temp_vol_list[0];
        assert_eq!(volume, 10.0);
    }

    // test_heat_battery_dry_core_extreme_temperatures is incomplete/ tests nothing, so not ported

    /// Test HeatBatteryDryCore with multiple services demanding energy
    #[rstest]
    fn test_heat_battery_dry_core_multiple_services_interaction(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        mock_control_space: Arc<SetpointTimeControl>,
        mock_control_dhw: Arc<SetpointTimeControl>,
        default_control_max: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let simtime = simulation_time.iter().current_iteration();

        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(2),
            1.0,
            Some(false),
        )
        .unwrap();

        let service1 = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space1",
            Some(mock_control_space.into()),
        );

        let service2 = HeatBatteryDryCore::create_service_hot_water_regular(
            heat_battery.clone(),
            "dhw1",
            CompositeRangeTimeControl::MinMax {
                control_min: mock_control_dhw.into(),
                control_max: default_control_max.into(),
            },
        );

        // Test services work correctly (i.e. we can access them
        let service1 = if let Ok(service) = service1 {
            service
        } else {
            panic!("Failed to create service1")
        };
        if service2.is_err() {
            panic!("Failed to create service2")
        };

        // energy_output_max from space service, net of the standing (case) loss
        // across both units (the equality with demand_energy is verified separately in
        // test_energy_output_max_matches_demand_energy_ceiling)
        let result1 = service1.energy_output_max(35., 10., None, simtime).unwrap();
        assert_relative_eq!(result1, 4.88410038485411, epsilon = 1e-7);

        // demand energy from services
        let result1 = service1
            .demand_energy(1.0, 50.0, 40.0, None, None, simtime)
            .unwrap();
        assert!(result1 >= 0.0);
    }

    // test_heat_battery_dry_core_base_service_is_on_without_control duplicates test_base_service_class_without_control

    #[rstest]
    fn test_heat_battery_dry_core_get_temp_hot_water_edge_cases(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let simtime = simulation_time.iter().current_iteration();

        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        let mock_cold_feed_10 = mock_cold_feed(Some(10.));

        // Test regular DHW service
        let service_regular = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_complex",
            65.0,
            mock_cold_feed_10,
        )
        .unwrap();

        // Test with very small volume (close to zero but not exactly zero)
        let temperature_volume = service_regular
            .get_temp_hot_water(0.0000001, None, simtime)
            .unwrap();
        assert_eq!(temperature_volume.len(), 1);

        // Test with multiple temperature/volume pairs (though only exercising the first simulation timestep)
        let temperature_volume = service_regular
            .get_temp_hot_water(10.0, None, simtime)
            .unwrap();
        assert_eq!(temperature_volume.len(), 1);
        assert_eq!(temperature_volume[0].1, 10.0);
    }

    // skip test_heat_battery_dry_core_water_regular_demand_edge_cases as uses spies

    #[rstest]
    fn test_heat_battery_dry_core_output_detailed_results_edge_cases(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        mock_control_space: Arc<SetpointTimeControl>,
        simulation_time: SimulationTime,
    ) {
        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(2),
            1.0,
            Some(false),
        )
        .unwrap();

        // Create and use a service to generate some results
        let service = HeatBatteryDryCore::create_service_space_heating(
            heat_battery.clone(),
            "space_service",
            Some(mock_control_space.into()),
        )
        .unwrap();

        let simtime = simulation_time.iter().current_iteration();

        // Demand energy multiple times
        for i in 0..3 {
            service
                .demand_energy(0.5 + i as f64 * 0.1, 50.0, 40.0, None, None, simtime)
                .unwrap();
        }

        // Call timestep_end to save results
        heat_battery.timestep_end(simtime).unwrap();

        // skipping setting up different lengths of inputs for output_detailed_results as these are ignored/unused
        let (results1, _) = heat_battery.output_detailed_results();

        assert!(results1.contains_key("auxiliary"));
    }

    #[rstest]
    fn test_heat_battery_dry_core_timestep_end_with_charging(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let simtime = simulation_time.iter().current_iteration();

        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(true),
        )
        .unwrap();

        // Set initial state
        heat_battery.set_state_of_charge(0.3);

        // Don't run any services, so time_remaining > 0
        // This should trigger the charging logic in timestep_end

        heat_battery.timestep_end(simtime).unwrap();
        let final_soc = heat_battery.state_of_charge();

        // SOC might increase due to charging (depends on charge control logic)
        assert!(final_soc >= 0.0);
        assert!(final_soc <= 1.0);

        // Time available
        assert_eq!(heat_battery.time_available(0., 1.), 1.);

        heat_battery
            .total_time_running_current_timestep
            .store(1., Ordering::SeqCst);
        heat_battery.set_detailed_results(vec![]);
        heat_battery.timestep_end(simtime).unwrap();

        // Get detailed results
        let (_, _) = heat_battery.output_detailed_results();

        assert_eq!(
            heat_battery.detailed_results.as_ref().unwrap().read()[0].non_service_energy_lost,
            0.0
        );
    }

    // skipped test_heat_battery_dry_core_demand_energy_not_implemented as this is enforced statically by the Rust compiler

    #[rstest]
    fn test_heat_battery_dry_core_battery_losses(
        heat_battery_input: HeatBattery,
        charge_control: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
    ) {
        // Test that get_battery_losses returns the recoverable fraction of standing losses.
        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        //  With no accumulated losses, nothing is creditable to internal gains
        assert_eq!(heat_battery.get_battery_losses(), 0.0);

        // Only the recoverable fraction (f_sto_m = 0.75, BS EN 15316-5:2017
        // Table B.3) of accumulated standing losses is returned for crediting
        // to internal gains; the remainder escapes the dwelling.
        heat_battery.battery_losses.store(1.0, Ordering::SeqCst);
        // 1.0 kWh raw loss * 1 unit * 0.75 recovery factor = 0.75 kWh
        assert_eq!(heat_battery.get_battery_losses(), 0.75);
        // The accumulator is reset once read
        assert_eq!(heat_battery.get_battery_losses(), 0.0);
    }

    // skipping test_heat_battery_dry_core_water_direct_complex_events as doesn't really make meaningful assertions
    // and needed embellishment of mocking code is not worth it for this

    // NB. in the Python this test is called test_heat_battery_edge_cases_with_loses (sic)
    #[rstest]
    #[ignore = "bad IVP solver case happens here"]
    fn test_heat_battery_edge_cases_with_losses(
        heat_battery_input: HeatBattery,
        charge_control_target_0: Arc<ChargeControl>,
        energy_supply: Arc<RwLock<EnergySupply>>,
        energy_supply_connection: EnergySupplyConnection,
        simulation_time: SimulationTime,
    ) {
        let simtime = simulation_time.iter().current_iteration();

        let heat_battery = HeatBatteryDryCore::new(
            &heat_battery_input,
            charge_control_target_0,
            energy_supply,
            energy_supply_connection,
            Some(1),
            1.0,
            Some(false),
        )
        .unwrap();

        // assertions for invalid modes do not need testing in the Rust as these are inexpressible using the OutputMode enums

        assert_eq!(
            heat_battery.energy_output_max(35., None, simtime).unwrap(),
            2.0
        );

        assert_eq!(
            heat_battery
                .energy_output_with_losses(OutputMode::Max, Some(0.0), None, simtime)
                .unwrap(),
            (0.0, 0.0, 0.0, 0.0, 0.0)
        );

        assert_eq!(
            heat_battery
                .energy_output_with_losses(OutputMode::Max, None, None, simtime)
                .unwrap(),
            (0.0, 0.0, 0.0, 0.0, 0.0)
        );

        // Base discharge integration terminates immediately when the core is empty,
        // taking the state-of-charge-reaches-zero branch
        assert_eq!(
            heat_battery
                .storage
                .read()
                .energy_output(OutputMode::Max, None, None, simtime)
                .unwrap(),
            (0.0, 0.0, 0.0, 0.0)
        );
    }

    /// Test DHW service with cold water temperature that varies with volume demanded
    #[rstest]
    fn test_demand_hot_water_with_varying_cold_temperatures(
        heat_battery: Arc<HeatBatteryDryCore>,
        simulation_time: SimulationTime,
    ) {
        let simtime = simulation_time.iter().current_iteration();
        let volumes_container: Arc<RwLock<Vec<f64>>> = Default::default();
        let mock_cold_feed =
            WaterSupply::VaryingTemp(VaryingTempWaterSupply::new(volumes_container.clone()));

        let service = HeatBatteryDryCore::create_service_hot_water_direct(
            heat_battery.clone(),
            "dhw_varying_temp",
            65.0,
            mock_cold_feed.clone(),
        )
        .unwrap();

        // Set reasonable SOC
        heat_battery.set_state_of_charge(0.8);

        // Test with different volume events
        let usage_events = vec![
            WaterEventResult {
                event_result_type: WaterEventResultType::Other, // the Python uses a nonexistent "HandWash" type here - this is the best equivalent
                temperature_warm: 35.0,
                volume_warm: 5.0,
                volume_hot: 5.0, // Small - should get 15°C
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Shower,
                temperature_warm: 38.0,
                volume_warm: 40.0,
                volume_hot: 25.0, // Medium - should get mix (15°C and 8°C)
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Bath,
                temperature_warm: 40.0,
                volume_warm: 80.0,
                volume_hot: 50.0, // Large - should get mix of all three temps
                event_duration: 0.,
            },
        ];

        // Execute
        let energy = service
            .demand_hot_water(Some(&usage_events), simtime)
            .unwrap();

        // Varify draw_off_water was called with correct volumes
        let draw_volumes = if let WaterSupply::VaryingTemp(varying_temp) = &mock_cold_feed {
            varying_temp.volumes_passed_to_draw_off_water()
        } else {
            vec![]
        };
        assert_eq!(draw_volumes.len(), 3);

        assert_eq!(draw_volumes[0], 5.0); // First event volume
        assert_eq!(draw_volumes[1], 25.0); // Second event volume
        assert_eq!(draw_volumes[2], 50.0); // Third event volume

        // Energy should be calculated based on varying temperatures
        assert_relative_eq!(energy, 2.0683333333333334, epsilon = 1e-7);

        // Test that different volumes give different inlet temperatures
        // Reset and test with single large volume
        volumes_container.write().clear();

        let single_large_event = [WaterEventResult {
            event_result_type: WaterEventResultType::Bath,
            temperature_warm: 40.0,
            volume_warm: 80.0,
            volume_hot: 40.0,
            event_duration: 0.,
        }];

        let energy_large = service
            .demand_hot_water(Some(&single_large_event), simtime)
            .unwrap();

        // For 40L: 10L@15°C + 20L@8°C + 10L@5°C
        // Average = (150 + 160 + 50) / 40 = 9°C

        // Now test with equivalent volume but as small draws
        volumes_container.write().clear();

        let multiple_small_events = [
            WaterEventResult {
                event_result_type: WaterEventResultType::Other, // Python uses nonexistent type "Small" here
                temperature_warm: 40.0,
                volume_warm: 10.0,
                volume_hot: 8.0,
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Other, // Python uses nonexistent type "Small" here
                temperature_warm: 40.0,
                volume_warm: 10.0,
                volume_hot: 8.0,
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Other, // Python uses nonexistent type "Small" here
                temperature_warm: 40.0,
                volume_warm: 10.0,
                volume_hot: 8.0,
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Other, // Python uses nonexistent type "Small" here
                temperature_warm: 40.0,
                volume_warm: 10.0,
                volume_hot: 8.0,
                event_duration: 0.,
            },
            WaterEventResult {
                event_result_type: WaterEventResultType::Other, // Python uses nonexistent type "Small" here
                temperature_warm: 40.0,
                volume_warm: 10.0,
                volume_hot: 8.0,
                event_duration: 0.,
            },
        ];

        let energy_small_batches = service
            .demand_hot_water(Some(&multiple_small_events), simtime)
            .unwrap();

        // Small batches all get 15°C water, so should need less energy than large draw
        // (less heating required when inlet is 15°C vs 9°C average)
        assert!(energy_small_batches < energy_large);
        assert_relative_eq!(energy_small_batches, 0.2901096300638098, epsilon = 1e-7);
        assert_relative_eq!(energy_large, 0.8779113842868205, epsilon = 1e-7);
    }

    // skipping test_demand_hot_water_zero_volume_continue as not high value and needs override of
    // single method on concrete type, which is not straightforwardly possible in Rust
}
