// This module provides structs to model time controls

use crate::core::schedule::validate_schedule_length;
use crate::core::simulation_time::{SimulationTimeIterator, Timestep, HOURS_IN_DAY};
use crate::core::units::{HOURS_PER_DAY, WATTS_PER_KILOWATT};
use crate::input::{
    ControlCombination, ControlCombinationOperation, ControlCombinations, ControlLogicType,
    ExternalSensor, ExternalSensorCorrelation, HeatSourceControlType, SetpointBoundsInput,
    SetpointChangeDirection, SmartApplianceBattery, MAIN_REFERENCE,
};
use accurate::{sum::Sum2, traits::*};
use anyhow::{anyhow, bail};
use approx::relative_eq;
use arcstr::ArcStr;
use atomic_float::AtomicF64;
use bounded_vec_deque::BoundedVecDeque;
use delegate::delegate;
use educe::Educe;
use indexmap::IndexMap;
use itertools::Itertools;
use parking_lot::RwLock;
use std::collections::VecDeque;
use std::fmt::Debug;
use std::iter::repeat;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

// NOTE that these types are based on TimeControlType enum in enums.py
// and exist to express the full set of possible input controls, but is _not_ for use to
// inject into individual domain models as the full set is too heterogenous.
#[derive(Clone, Debug)]
pub(crate) enum Control {
    OnOffTime(Arc<OnOffTimeControl>),
    SetpointTime(Arc<SetpointTimeControl>),
    Charge(Arc<ChargeControl>),
    OnOffMinimisingTime(Arc<OnOffCostMinimisingTimeControl>),
    CombinationTime(Arc<CombinationTimeControl>),
    RangeTime(Arc<RangeTimeControl>),
    #[cfg(test)]
    #[allow(dead_code)]
    Mock(MockControl),
}

/// The TimeControl is a group of fairly heterogenous controls as defined in the upstream Python.
/// Typically the variants would be broken out into relevant variants rather than calling a method
/// on this enum for delegation. (`is_on()` is provided as this is common)
/// ChargeControl has been added as a possible variant here, as while the typing in the Python suggests
/// that it is not a possible variant
#[derive(Clone, Debug)]
pub(crate) enum TimeControl {
    OnOff(Arc<OnOffTimeControl>),
    OnOffCostMinimising(Arc<OnOffCostMinimisingTimeControl>),
    Setpoint(Arc<SetpointTimeControl>),
    Combination(Arc<CombinationTimeControl>),
    Charge(Arc<ChargeControl>),
}

impl TimeControl {
    delegate! {
        to match self {
            TimeControl::OnOff(control) => control,
            TimeControl::OnOffCostMinimising(control) => control,
            TimeControl::Setpoint(control) => control,
            TimeControl::Combination(control) => control,
            TimeControl::Charge(control) => control,
        } {
            pub(crate) fn is_on(&self, timestep: Timestep) -> bool;
        }
    }
}

impl From<Control> for Option<TimeControl> {
    fn from(control: Control) -> Self {
        match control {
            Control::OnOffTime(control) => Some(TimeControl::OnOff(control)),
            Control::SetpointTime(control) => Some(TimeControl::Setpoint(control)),
            Control::OnOffMinimisingTime(control) => {
                Some(TimeControl::OnOffCostMinimising(control))
            }
            Control::CombinationTime(control) => Some(TimeControl::Combination(control)),
            Control::Charge(_) | Control::RangeTime(_) => None,
            #[cfg(test)]
            Control::Mock(_) => None,
        }
    }
}

impl From<SetpointTimeControl> for TimeControl {
    fn from(control: SetpointTimeControl) -> Self {
        TimeControl::Setpoint(Arc::new(control))
    }
}

impl From<OnOffTimeControl> for TimeControl {
    fn from(control: OnOffTimeControl) -> Self {
        TimeControl::OnOff(Arc::new(control))
    }
}

/// An enum containing all controls that can be expressed as on or off.
// (In the upstream Python this is the equivalent of all controls whose classes have ControlSimple
// as an ancestor in the class hierarchy, plus RangeTimeControl which has the `is_on` method.)
// TL;DR: the equivalent Python type is `ControlSimple | RangeTimeControl`
#[derive(Clone, Debug)]
pub(crate) enum OnOffControl {
    OnOffTime(Arc<OnOffTimeControl>),
    OnOffMinimisingTime(Arc<OnOffCostMinimisingTimeControl>),
    ControlWithSetpoint(ControlSetPoint),
    RangeTime(Arc<RangeTimeControl>),
}

impl OnOffControl {
    delegate! {
        to match self {
            OnOffControl::OnOffTime(control) => control,
            OnOffControl::OnOffMinimisingTime(control) => control,
            OnOffControl::ControlWithSetpoint(control) => control,
            OnOffControl::RangeTime(control) => control,
        } {
            pub(crate) fn is_on(&self, timestep: Timestep) -> bool;
        }
    }

    pub(crate) fn in_required_period(&self, timestep: Timestep) -> Option<bool> {
        match self {
            OnOffControl::OnOffTime(control) => control.in_required_period(timestep),
            OnOffControl::OnOffMinimisingTime(control) => control.in_required_period(timestep),
            OnOffControl::ControlWithSetpoint(control) => control.in_required_period(timestep),
            OnOffControl::RangeTime(control) => Some(control.in_required_period(timestep)),
        }
    }
}

impl From<Control> for OnOffControl {
    fn from(control: Control) -> Self {
        match control {
            Control::OnOffTime(control) => OnOffControl::OnOffTime(control),
            Control::OnOffMinimisingTime(control) => OnOffControl::OnOffMinimisingTime(control),
            Control::SetpointTime(control) => {
                OnOffControl::ControlWithSetpoint(ControlSetPoint::SetpointTime(control))
            }
            Control::CombinationTime(control) => {
                OnOffControl::ControlWithSetpoint(ControlSetPoint::CombinationTime(control))
            }
            Control::Charge(control) => OnOffControl::ControlWithSetpoint(ControlSetPoint::Charge(
                ChargeControlSetPointAdapter::new(control),
            )),
            Control::RangeTime(control) => OnOffControl::RangeTime(control),
            #[cfg(test)]
            Control::Mock(_) => todo!(),
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) enum SetpointOrCombinationControl {
    SetpointTime(Arc<SetpointTimeControl>),
    CombinationTime(Arc<CombinationTimeControl>),
}

impl SetpointOrCombinationControl {
    pub(crate) fn setpnt(&self, timestep: Timestep) -> Option<f64> {
        match self {
            SetpointOrCombinationControl::SetpointTime(control) => control.setpnt(timestep),
            SetpointOrCombinationControl::CombinationTime(control) => control.setpnt(timestep),
        }
    }

    pub(crate) fn is_on(&self, timestep: Timestep) -> bool {
        match self {
            SetpointOrCombinationControl::SetpointTime(control) => control.is_on(timestep),
            SetpointOrCombinationControl::CombinationTime(control) => control.is_on(timestep),
        }
    }

    pub(crate) fn in_required_period(&self, timestep: Timestep) -> Option<bool> {
        match self {
            SetpointOrCombinationControl::SetpointTime(control) => {
                Some(control.in_required_period(timestep))
            }
            SetpointOrCombinationControl::CombinationTime(control) => {
                control.in_required_period(timestep)
            }
        }
    }
}

impl From<Control> for Option<SetpointOrCombinationControl> {
    fn from(control: Control) -> Self {
        match control {
            Control::SetpointTime(control) => {
                Some(SetpointOrCombinationControl::SetpointTime(control))
            }
            Control::CombinationTime(control) => {
                Some(SetpointOrCombinationControl::CombinationTime(control))
            }
            _ => None,
        }
    }
}

use crate::compare_floats::min_of_2;
use crate::core::energy_supply::energy_supply::EnergySupply;
use crate::corpus::{ExternalAirTempWithOffsetFn, ObscureErrorReporter};

#[derive(Clone, Debug)]
pub(crate) enum ControlSetPoint {
    SetpointTime(Arc<SetpointTimeControl>),
    CombinationTime(Arc<CombinationTimeControl>),
    Charge(ChargeControlSetPointAdapter),
    #[cfg(test)]
    Mock(MockControl),
}

impl ControlSetPoint {
    delegate! {
        to match self {
            ControlSetPoint::SetpointTime(x) => x,
            ControlSetPoint::CombinationTime(x) => x,
            ControlSetPoint::Charge(x) => x,
            #[cfg(test)]
            ControlSetPoint::Mock(x) => x,
        } {
            pub(crate) fn is_on(&self, timestep: Timestep) -> bool;
            pub(crate) fn setpnt(&self, timestep: Timestep) -> Option<f64>;
            pub(crate) fn setpnt_required(&self, timestep: Timestep) -> Option<f64>;
        }
    }

    pub(crate) fn in_required_period(&self, timestep: Timestep) -> Option<bool> {
        match self {
            ControlSetPoint::SetpointTime(x) => Some(x.in_required_period(timestep)),
            ControlSetPoint::CombinationTime(x) => x.in_required_period(timestep),
            ControlSetPoint::Charge(x) => x.in_required_period(timestep),
            #[cfg(test)]
            ControlSetPoint::Mock(x) => x.in_required_period(timestep),
        }
    }
}

impl From<Control> for Option<ControlSetPoint> {
    fn from(control: Control) -> Self {
        match control {
            Control::SetpointTime(control) => ControlSetPoint::SetpointTime(control).into(),
            Control::CombinationTime(control) => ControlSetPoint::CombinationTime(control).into(),
            Control::Charge(control) => {
                ControlSetPoint::Charge(ChargeControlSetPointAdapter(control)).into()
            }
            Control::OnOffTime(_) | Control::OnOffMinimisingTime(_) | Control::RangeTime(_) => None,
            #[cfg(test)]
            Control::Mock(_) => None,
        }
    }
}

impl From<Arc<SetpointTimeControl>> for ControlSetPoint {
    fn from(control: Arc<SetpointTimeControl>) -> Self {
        ControlSetPoint::SetpointTime(control)
    }
}

impl From<SetpointOrCombinationControl> for ControlSetPoint {
    fn from(control: SetpointOrCombinationControl) -> Self {
        match control {
            SetpointOrCombinationControl::SetpointTime(control) => {
                ControlSetPoint::SetpointTime(control)
            }
            SetpointOrCombinationControl::CombinationTime(control) => {
                ControlSetPoint::CombinationTime(control)
            }
        }
    }
}

#[cfg(test)]
impl From<CombinationTimeControl> for ControlSetPoint {
    fn from(control: CombinationTimeControl) -> Self {
        ControlSetPoint::CombinationTime(Arc::new(control))
    }
}

#[derive(Debug)]
pub(crate) enum HeatSourceControl {
    HotWaterTimer(Control),
    WindowOpening(Control),
}

impl HeatSourceControl {
    pub(crate) fn has_type(&self, control_type: HeatSourceControlType) -> bool {
        match control_type {
            HeatSourceControlType::HotWaterTimer => {
                matches!(self, HeatSourceControl::HotWaterTimer(_))
            }
            HeatSourceControlType::WindowOpening => {
                matches!(self, HeatSourceControl::WindowOpening(_))
            }
        }
    }

    pub(crate) fn get(&self) -> Control {
        match self {
            HeatSourceControl::HotWaterTimer(control) => control.clone(),
            HeatSourceControl::WindowOpening(control) => control.clone(),
        }
    }
}

/// An object to model a time-only control with on/off (not modulating) operation
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct OnOffTimeControl {
    /// list of boolean values where true means "on" (one entry per hour)
    schedule: Vec<Option<bool>>,
    start_day: u32,
    time_series_step: f64,
}

impl OnOffTimeControl {
    pub(crate) fn new(
        schedule: Vec<Option<bool>>,
        start_day: u32,
        time_series_step: f64,
    ) -> OnOffTimeControl {
        OnOffTimeControl {
            schedule,
            start_day,
            time_series_step,
        }
    }

    pub(crate) fn is_on(&self, timestep: Timestep) -> bool {
        self.schedule[timestep.time_series_idx(self.start_day, self.time_series_step)]
            .unwrap_or(false)
    }

    pub(crate) fn in_required_period(&self, _timestep: Timestep) -> Option<bool> {
        None
    }
}

/// An object to model a control that governs electrical charging of a heat storage device
/// that can respond to signals from the grid, for example when carbon intensity is low
#[derive(Clone, Educe)]
#[educe(Debug)]
pub(crate) struct ChargeControl {
    logic_type: ControlLogicType,
    charge_time_control: OnOffControl,
    start_day: u32,
    time_series_step: f64,
    charge_level: Vec<Option<f64>>,
    temp_charge_cut: Option<f64>,
    temp_charge_cut_delta: Option<Vec<f64>>,
    #[educe(Debug(ignore))]
    external_temp_with_offset_fn: Option<ExternalAirTempWithOffsetFn>,
    external_sensor: Option<ExternalSensor>,
    heat_retention_data: Option<ChargeControlHeatRetentionFields>,
    charge_calc_time: f64,
    obscure_error_reporter: ObscureErrorReporter,
}

#[derive(Clone, Debug)]
pub(crate) struct ChargeControlHeatRetentionFields {
    steps_day: usize,
    demand: Arc<RwLock<BoundedVecDeque<Option<f64>>>>,
    past_ext_temp: Arc<RwLock<BoundedVecDeque<Option<f64>>>>,
    future_ext_temp: Arc<RwLock<BoundedVecDeque<Option<f64>>>>,
    energy_to_store: Arc<RwLock<Option<f64>>>,
}

impl ChargeControl {
    /// Construct a ChargeControl object
    /// Arguments:
    /// * `logic_type`              - ControlLogicType enum
    /// * `charge_time_control`     - list of boolean values where true means "on" (one entry per hour) or a Control object
    /// * `simulation_time`         - reference to SimulationTime object
    /// * `start_day`               - first day of the time series, day of the year, 0 to 365 (single value)
    /// * `time_series_step`        - timestep of the time series data, in hours__get_heat_cool_systems_for_zone
    /// * `charge_level`            - Proportion of the charge targeted for each day
    /// * `temp_charge_cut`         - Room temperature at which, if sensed during a charging hour, the control stops charging
    ///                             (Required for AUTOMATIC, CELECT, and HHRSH logic types only)
    /// * `temp_charge_cut_delta`   - array with values for a temperature adjustment which is applied
    ///                                  to the nominal internal air temperature above which the control stops
    ///                                  charging the device with heat.
    ///                                  (Optional for AUTOMATIC, CELECT, and HHRSH logic types)
    /// * `extcond`                 - reference to ExternalConditions object (for HHRSH and HEAT_BATTERY logic)
    /// * `external_sensor`         - external weather sensor that acts as a limiting device to prevent storage
    ///                                  heaters from overcharging (for AUTOMATIC and CELECT logic)
    /// * `charge_calc_time`        - Indicates from which hour of the day the system starts to target the charge level
    ///                             for the next day rather than the current day
    pub(crate) fn new(
        logic_type: ControlLogicType,
        charge_time_control: impl Into<ScheduleOrOnOffControl>,
        simulation_time_iterator: &SimulationTimeIterator,
        start_day: u32,
        time_series_step: f64,
        charge_level: Vec<Option<f64>>,
        temp_charge_cut: Option<f64>,
        temp_charge_cut_delta: Option<Vec<f64>>,
        external_temp_with_offset_fn: Option<ExternalAirTempWithOffsetFn>,
        external_sensor: Option<ExternalSensor>,
        charge_calc_time: Option<f64>,
        obscure_error_reporter: ObscureErrorReporter,
    ) -> anyhow::Result<Self> {
        let charge_time_control = charge_time_control.into();

        if let Some(ref temp_charge_cut_delta) = temp_charge_cut_delta {
            validate_schedule_length(
                temp_charge_cut_delta,
                simulation_time_iterator
                    .total_steps_based_on_step(start_day, Some(time_series_step))?,
            )?;
        };
        let simulation_timestep = simulation_time_iterator.step_in_hours();
        let charge_calc_time = charge_calc_time.unwrap_or(21.);

        let heat_retention_data: Option<ChargeControlHeatRetentionFields> = match logic_type {
            ControlLogicType::Manual => {
                // do nothing
                None
            }
            ControlLogicType::Automatic => {
                if temp_charge_cut.is_none() {
                    bail!("Automatic ChargeControl definition is missing input parameters.");
                }
                None
            }
            ControlLogicType::Celect => {
                if temp_charge_cut.is_none() {
                    bail!("Celect ChargeControl definition is missing input parameters.");
                }
                None
            }
            ControlLogicType::Hhrsh => {
                if temp_charge_cut.is_none() {
                    bail!("Hhrsh ChargeControl definition is missing input temp_charge_cut parameters.");
                }

                let external_temp_with_offset_fn =
                    if let Some(external_temp_with_offset_fn) = &external_temp_with_offset_fn {
                        external_temp_with_offset_fn.clone()
                    } else {
                        bail!(
                        "Hhrsh ChargeControl definition is missing access to external conditions."
                    );
                    };

                // Initialize HHRSH-specific attributes
                let steps_day = (HOURS_PER_DAY as f64 / simulation_timestep) as usize;
                let demand = Arc::new(RwLock::new(BoundedVecDeque::from_iter(
                    repeat(None),
                    steps_day,
                )));
                let past_ext_temp = Arc::new(RwLock::new(BoundedVecDeque::from_iter(
                    repeat(None),
                    steps_day,
                )));
                let future_ext_temp = Arc::new(RwLock::new(BoundedVecDeque::from_iter(
                    repeat(Some(0.0)),
                    steps_day,
                )));
                for i in 0..steps_day {
                    future_ext_temp
                        .write()
                        .push_back(Some(external_temp_with_offset_fn(
                            simulation_time_iterator.current_iteration(),
                            i,
                        )));
                }
                let energy_to_store = Arc::new(RwLock::new(Some(0.0)));
                Some(ChargeControlHeatRetentionFields {
                    steps_day,
                    demand,
                    past_ext_temp,
                    future_ext_temp,
                    energy_to_store,
                })

                // TODO (from Python) Consider adding solar data for HHRSH logic in addition to heating degree hours.
            }
            ControlLogicType::HeatBattery => {
                // Heat battery doesn't require temp_charge_cut but needs other parameters
                let external_temp_with_offset_fn = if let Some(external_temp_with_offset_fn) =
                    &external_temp_with_offset_fn
                {
                    external_temp_with_offset_fn.clone()
                } else {
                    bail!("Heat_battery ChargeControl definition is missing access to external conditions.");
                };

                // Initialize heat battery-specific attributes
                let steps_day = (HOURS_PER_DAY as f64 / simulation_timestep) as usize;
                let demand = Arc::new(RwLock::new(BoundedVecDeque::from_iter(
                    repeat(None),
                    steps_day,
                )));
                let past_ext_temp = Arc::new(RwLock::new(BoundedVecDeque::from_iter(
                    repeat(None),
                    steps_day,
                )));
                let future_ext_temp = Arc::new(RwLock::new(BoundedVecDeque::from_iter(
                    repeat(Some(0.0)),
                    steps_day,
                )));
                for i in 0..steps_day {
                    future_ext_temp
                        .write()
                        .push_back(Some(external_temp_with_offset_fn(
                            simulation_time_iterator.current_iteration(),
                            i,
                        )));
                }
                let energy_to_store = Arc::new(RwLock::new(Some(0.0)));
                Some(ChargeControlHeatRetentionFields {
                    steps_day,
                    demand,
                    past_ext_temp,
                    future_ext_temp,
                    energy_to_store,
                })
            }
        };

        let charge_time_control = match charge_time_control {
            ScheduleOrOnOffControl::Schedule(schedule) => {
                OnOffControl::OnOffTime(Arc::new(OnOffTimeControl {
                    schedule: schedule.into_iter().map(Some).collect(),
                    start_day,
                    time_series_step,
                }))
            }
            ScheduleOrOnOffControl::Control(control) => control,
        };

        Ok(Self {
            logic_type,
            charge_time_control,
            start_day,
            time_series_step,
            charge_level,
            temp_charge_cut,
            temp_charge_cut_delta,
            external_temp_with_offset_fn,
            external_sensor,
            heat_retention_data,
            charge_calc_time,
            obscure_error_reporter,
        })
    }

    pub(crate) fn logic_type(&self) -> ControlLogicType {
        self.logic_type
    }

    // In Python there is an abstract method target_charge on the ControlCharge class and a concrete implementation here
    /// Return the charge level value from the list given in inputs; one value per day
    pub(crate) fn target_charge(&self, simtime: Timestep, temp_air: Option<f64>) -> f64 {
        // Calculate target charge nominal when unit is on
        let mut target_charge_nominal = if self.is_on(simtime) {
            self.charge_level
                [simtime.time_series_idx_days(self.start_day, Some(self.charge_calc_time))]
            .unwrap_or_default()
        } else {
            // If unit is off send 0.0 for target charge
            0.
        };

        match self.logic_type {
            ControlLogicType::Manual => target_charge_nominal,
            _ => {
                // automatic, celect and hhrsh control include temperature charge cut logic
                let temp_charge_cut = self.temp_charge_cut_corr(simtime);

                if temp_charge_cut.is_some_and(|temp_charge_cut| {
                    temp_air.is_some_and(|temp_air| {
                        temp_air > temp_charge_cut
                            || relative_eq!(
                                temp_air,
                                temp_charge_cut,
                                epsilon = 1e-10,
                                max_relative = 1e-9
                            )
                    })
                }) {
                    // Control logic cut when temp_air is over temp_charge cut
                    target_charge_nominal = 0.;
                }

                match self.logic_type {
                    ControlLogicType::Automatic => {
                        // Automatic charge control can be achieved using internal thermostat(s) to
                        // control the extent of charging of the heaters. All or nothing approach

                        // Controls can also be supplemented by an external weather sensor,
                        // which tends to act as a limiting device to prevent the storage heaters from overcharging.
                        if let (Some(external_sensor), Some(external_temp_with_offset_fn)) = (
                            self.external_sensor.as_ref(),
                            self.external_temp_with_offset_fn.as_ref(),
                        ) {
                            let limit = self.get_limit_factor(
                                external_temp_with_offset_fn(simtime, 0),
                                &external_sensor.correlation,
                            );
                            target_charge_nominal * limit
                        } else {
                            target_charge_nominal
                        }
                    }
                    ControlLogicType::Celect => {
                        // A CELECT-type controller has electronic sensors throughout the dwelling linked
                        // to a central control device. It monitors the individual room sensors and optimises
                        // the charging of all the storage heaters individually (and may select direct acting
                        // heaters in preference to storage heaters).
                        //
                        // Initial CELECT-type logic based on AUTOMATIC until additional literature for
                        // CELECT types is identified
                        //
                        // Controls can also be supplemented by an external weather sensor,
                        // which tends to act as a limiting device to prevent the storage heaters from overcharging.
                        if let (Some(external_sensor), Some(external_temp_with_offset_fn)) = (
                            self.external_sensor.as_ref(),
                            self.external_temp_with_offset_fn.as_ref(),
                        ) {
                            let limit = self.get_limit_factor(
                                external_temp_with_offset_fn(simtime, 0),
                                &external_sensor.correlation,
                            );
                            target_charge_nominal * limit
                        } else {
                            target_charge_nominal
                        }
                    }
                    ControlLogicType::Hhrsh | ControlLogicType::HeatBattery => {
                        // A ‘high heat retention storage heater’ is one with heat retention not less
                        // than 45% measured according to BS EN 60531. It incorporates a timer, electronic
                        // room thermostat and fan to control the heat output. It is also able to estimate
                        // the next day’s heating demand based on external temperature, room temperature
                        // settings and heat demand periods.
                        if target_charge_nominal != 0. {
                            1.
                        } else {
                            0.
                        }
                    }
                    ControlLogicType::Manual => unreachable!(),
                }
            }
        }
    }

    pub(crate) fn energy_to_store(
        &self,
        energy_demand: f64,
        base_temp: f64,
        simtime: Timestep,
    ) -> Option<f64> {
        // ugly, but this method cannot be called when control does not have HHRSH or Heat Battery logic type
        let heat_retention_data = if let Some(heat_retention_data) =
            self.heat_retention_data.as_ref()
        {
            heat_retention_data
        } else {
            unreachable!("energy_to_store() should not be called when control does not have HHRSH or HeatBattery logic type.");
        };
        let ChargeControlHeatRetentionFields {
            steps_day,
            demand,
            past_ext_temp,
            future_ext_temp,
            energy_to_store: energy_to_store_atomic,
        } = heat_retention_data;
        demand.write().push_front(Some(energy_demand));
        if let Some(external_temp_with_offset_fn) = self.external_temp_with_offset_fn.as_ref() {
            future_ext_temp
                .write()
                .push_front(Some(external_temp_with_offset_fn(simtime, *steps_day)));
            past_ext_temp
                .write()
                .push_front(Some(external_temp_with_offset_fn(simtime, 0)));
        }

        let future_hdh =
            self.calculate_heating_degree_hours(future_ext_temp.read().as_ref(), base_temp);
        let past_hdh =
            self.calculate_heating_degree_hours(past_ext_temp.read().as_ref(), base_temp);

        let energy_to_store = if !self.is_on(simtime) {
            Some(0.)
        } else {
            match (future_hdh, past_hdh) {
                (None, _) | (_, None) => None,
                // Can't calculate tomorrow's demand if no past_hdh, so assume zero to store
                (_, Some(x)) if relative_eq!(x, 0., epsilon = 1e-10) => Some(0.),
                (Some(future_hdh), Some(past_hdh)) => Some(
                    future_hdh / past_hdh
                        * demand
                            .read()
                            .iter()
                            .flatten()
                            .copied()
                            .sum_with_accumulator::<Sum2<_>>(),
                ),
            }
        };

        *energy_to_store_atomic.write() = energy_to_store;

        energy_to_store
    }

    ///Correct nominal/json temp_charge_cut with monthly table
    /// Arguments
    /// returns -- temp_charge_cut (corrected)
    pub(crate) fn temp_charge_cut_corr(&self, simtime: Timestep) -> Option<f64> {
        if let Some(temp_charge_cut) = self.temp_charge_cut.as_ref() {
            let temp_charge_cut_delta =
                if let Some(temp_charge_cut_delta) = self.temp_charge_cut_delta.as_ref() {
                    temp_charge_cut_delta
                        [simtime.time_series_idx(self.start_day, self.time_series_step)]
                } else {
                    0.0
                };

            Some(temp_charge_cut + temp_charge_cut_delta)
        } else {
            // Return None if temp_charge_cut is not set (e.g., for heat batteries)
            None
        }
    }

    fn calculate_heating_degree_hours(
        &self,
        temps: &VecDeque<Option<f64>>,
        base_temp: f64,
    ) -> Option<f64> {
        let mut total_hdh = 0.;
        for temp in temps {
            if let Some(temp) = temp {
                let hdh = (base_temp - *temp).max(0.);
                total_hdh += hdh;
            } else {
                return None;
            }
        }

        Some(total_hdh)
    }

    fn get_limit_factor(
        &self,
        external_temperature: f64,
        correlations: &[ExternalSensorCorrelation], // passing this param in explicitly as this method should only be called when correlations are available in the caller's context
    ) -> f64 {
        // Edge cases: If temperature is below the first point or above the last point
        let first_correlation = correlations
            .first()
            .expect("External sensor correlation was not expected to be empty.");
        let last_correlation = correlations
            .last()
            .expect("External sensor correlation was not expected to be empty.");
        if external_temperature < first_correlation.temperature
            || relative_eq!(
                external_temperature,
                first_correlation.temperature,
                epsilon = 1e-10,
                max_relative = 1e-9
            )
        {
            return first_correlation.max_charge;
        } else if external_temperature > last_correlation.temperature
            || relative_eq!(
                external_temperature,
                last_correlation.temperature,
                epsilon = 1e-10,
                max_relative = 1e-9
            )
        {
            return last_correlation.max_charge;
        }

        // Linear interpolation
        for i in 1..correlations.len() {
            let ExternalSensorCorrelation {
                temperature: temp_1,
                max_charge: max_charge_1,
            } = correlations[i - 1];
            let ExternalSensorCorrelation {
                temperature: temp_2,
                max_charge: max_charge_2,
            } = correlations[i];

            if !relative_eq!(temp_1, temp_2)
                && (temp_1 < external_temperature
                    || relative_eq!(
                        temp_1,
                        external_temperature,
                        epsilon = 1e-10,
                        max_relative = 1e-9
                    ))
                && (external_temperature < temp_2
                    || relative_eq!(
                        temp_2,
                        external_temperature,
                        epsilon = 1e-10,
                        max_relative = 1e-9
                    ))
            {
                // perform linear interpolation
                let slope = (max_charge_2 - max_charge_1) / (temp_2 - temp_1);
                let limit = max_charge_1 + slope * (external_temperature - temp_1);
                return limit;
            }
        }

        self.obscure_error_reporter.report(anyhow!("Calculation of limiting factor linked to external sensor for automatic control failed.")).and_return(0.)
    }

    pub fn in_required_period(&self, timestep: Timestep) -> bool {
        self.is_on(timestep)
    }

    pub fn setpnt(&self, timestep: Timestep) -> Option<f64> {
        if !self.charge_time_control.is_on(timestep) {
            None
        } else {
            Some(self.target_charge(timestep, None))
        }
    }

    // In Python this is inherited from the BoolTimeControl class
    pub fn is_on(&self, timestep: Timestep) -> bool {
        self.charge_time_control.is_on(timestep)
    }

    #[cfg(test)]
    pub(crate) fn charge_level(&self) -> Vec<Option<f64>> {
        self.charge_level.clone()
    }
}

/// Adapter that exposes a ChargeControl as a ControlSetPoint.
///
/// Returns the target charge value as the setpoint when the charge
/// schedule is active, and None when it is not.  This allows a
/// ChargeControl to be referenced by a RangeTimeControl as either
/// the upper or lower schedule source.
#[repr(transparent)]
#[derive(Clone, Debug)]
pub(crate) struct ChargeControlSetPointAdapter(Arc<ChargeControl>);

impl ChargeControlSetPointAdapter {
    pub(crate) fn new(control: impl Into<Arc<ChargeControl>>) -> Self {
        Self(control.into())
    }

    delegate! {
        to self.0 {
            pub(crate) fn is_on(&self, timestep: Timestep) -> bool;

            #[call(is_on)]
            #[into]
            pub(crate) fn in_required_period(&self, timestep: Timestep) -> Option<bool>;
        }
    }

    pub(crate) fn setpnt(&self, timestep: Timestep) -> Option<f64> {
        self.0
            .is_on(timestep)
            .then(|| self.0.target_charge(timestep, None))
    }

    pub(crate) fn setpnt_required(&self, timestep: Timestep) -> Option<f64> {
        self.setpnt(timestep)
    }
}

#[derive(Clone, Debug)]
pub(crate) struct OnOffCostMinimisingTimeControl {
    schedule: Vec<f64>,
    start_day: u32,
    time_series_step: f64,
    time_on_daily: f64,
    on_off_schedule: Vec<bool>,
}

impl OnOffCostMinimisingTimeControl {
    /// Construct an OnOffCostMinimisingControl object
    ///
    /// Arguments:
    /// * `schedule` - list of cost values (one entry per time_series_step)
    /// * `simulation_time` - reference to SimulationTime object
    /// * `start_day` - first day of the time series, day of the year, 0 to 365 (single value)
    /// * `time_series_step` - timestep of the time series data, in hours
    /// * `time_on_daily` - number of "on" hours to be set per day
    pub(crate) fn new(
        schedule: Vec<f64>,
        simulation_time_iterator: &SimulationTimeIterator,
        start_day: u32,
        time_series_step: f64,
        time_on_daily: f64,
    ) -> anyhow::Result<Self> {
        validate_schedule_length(
            &schedule,
            simulation_time_iterator
                .total_steps_based_on_step(start_day, Some(time_series_step))?,
        )?;

        let timesteps_per_day = (HOURS_IN_DAY as f64 / time_series_step) as usize;
        let timesteps_on_daily = (time_on_daily / time_series_step) as usize;
        let time_series_len_days =
            ((schedule.len() as f64 * time_series_step / HOURS_IN_DAY as f64).ceil()) as usize;

        // For each day of schedule, find the specified number of hours with the lowest cost
        let mut on_off_schedule: Vec<bool> = vec![];
        for day in 0..time_series_len_days {
            // Get part of the schedule for current day
            let schedule_day_start = day * timesteps_per_day;
            let schedule_day_end = schedule_day_start + timesteps_per_day;

            // Added below check in the Rust before we try to access `schedule` elements by range
            // just below. This ensures that we handle the case when the end of the range is greater
            // than the length of the schedule (otherwise we'd get a panic in Rust). Python is more
            // lenient and will assume access elements up to the last one and will not error.
            let schedule_day = schedule[schedule_day_start..schedule_day_end].to_vec();

            // Find required number of timesteps with lowest costs
            let mut schedule_day_cost_lowest = schedule_day.clone();
            schedule_day_cost_lowest.sort_by(f64::total_cmp);
            let schedule_day_cost_lowest = schedule_day_cost_lowest[0..timesteps_on_daily]
                .iter()
                .dedup()
                .collect_vec();

            // Initialise boolean schedule for day
            let mut schedule_onoff_day = vec![false; timesteps_per_day];

            // Set lowest cost times to True, then next lowest etc. until required
            // number of timesteps have been set to True
            if schedule_onoff_day.len() != schedule_day.len() {
                bail!("Different lengths for schedule_onoff_day and schedule_day")
            }

            let mut timesteps_to_be_allocated = timesteps_on_daily;
            for cost in schedule_day_cost_lowest.iter() {
                for (idx, entry) in schedule_day.iter().enumerate() {
                    if timesteps_to_be_allocated < 1 {
                        break;
                    }
                    if entry == *cost {
                        schedule_onoff_day[idx] = true;
                        timesteps_to_be_allocated -= 1;
                    }
                }
            }
            // Add day of schedule to overall
            on_off_schedule.extend(schedule_onoff_day);
        }

        Ok(OnOffCostMinimisingTimeControl {
            schedule,
            start_day,
            time_series_step,
            time_on_daily,
            on_off_schedule,
        })
    }

    /// Return true if control will allow system to run
    fn is_on(&self, timestep: Timestep) -> bool {
        self.on_off_schedule[timestep.time_series_idx(self.start_day, self.time_series_step)]
    }

    pub(crate) fn in_required_period(&self, _timestep: Timestep) -> Option<bool> {
        None
    }

    pub(crate) fn setpnt(&self, _timestep: Timestep) -> Option<f64> {
        None
    }
}

#[derive(Clone, Debug)]
pub(crate) enum ScheduleOrOnOffControl {
    Schedule(Vec<bool>),
    Control(OnOffControl),
}

impl From<Vec<bool>> for ScheduleOrOnOffControl {
    fn from(vec: Vec<bool>) -> Self {
        ScheduleOrOnOffControl::Schedule(vec)
    }
}

impl From<OnOffControl> for ScheduleOrOnOffControl {
    fn from(control: OnOffControl) -> Self {
        ScheduleOrOnOffControl::Control(control)
    }
}

#[derive(Clone, Debug)]
pub(crate) enum ScheduleOrSetpointControl {
    Schedule(Vec<Option<f64>>),
    Control(ControlSetPoint),
}

impl From<Vec<Option<f64>>> for ScheduleOrSetpointControl {
    fn from(vec: Vec<Option<f64>>) -> Self {
        ScheduleOrSetpointControl::Schedule(vec)
    }
}

impl From<ControlSetPoint> for ScheduleOrSetpointControl {
    fn from(control: ControlSetPoint) -> Self {
        ScheduleOrSetpointControl::Control(control)
    }
}

#[derive(Clone, Debug)]
pub(crate) struct RangeTimeControl {
    schedule_lower: ScheduleOrSetpointControl,
    schedule_upper: ScheduleOrSetpointControl,
    start_day: u32,
    time_series_step: f64,
    timesteps_advstart: u32,
}

impl RangeTimeControl {
    pub fn new(
        schedule_lower: impl Into<ScheduleOrSetpointControl>,
        schedule_upper: impl Into<ScheduleOrSetpointControl>,
        simulation_timestep: f64,
        start_day: u32,
        time_series_step: f64,
        duration_advanced_start: Option<f64>,
    ) -> anyhow::Result<Self> {
        let duration_advanced_start = duration_advanced_start.unwrap_or(0.);

        let schedule_lower = schedule_lower.into();
        let schedule_upper = schedule_upper.into();

        if let (
            ScheduleOrSetpointControl::Schedule(ref lower),
            ScheduleOrSetpointControl::Schedule(ref upper),
        ) = (&schedule_lower, &schedule_upper)
        {
            if lower.len() != upper.len() {
                bail!("schedule_lower and schedule_upper must be of the same length")
            }

            for i in 0..lower.len() {
                if lower[i].is_some() && upper[i].is_some() && lower[i] > upper[i] {
                    bail!("Entries in schedule_lower must be lower than or equal to the corresponding entry in schedule_upper")
                }
            }
        }

        let timesteps_advstart = (duration_advanced_start / simulation_timestep).round() as u32;

        Ok(Self {
            schedule_lower,
            schedule_upper,
            start_day,
            time_series_step,
            timesteps_advstart,
        })
    }

    fn schedule_idx(&self, timestep: Timestep) -> usize {
        timestep.time_series_idx(self.start_day, self.time_series_step)
    }

    fn find_setpnt(
        &self,
        t_idx: usize,
        timestep: Timestep,
        schedule: &ScheduleOrSetpointControl,
    ) -> Option<f64> {
        let setpnt = match schedule {
            ScheduleOrSetpointControl::Schedule(schedule) => schedule[t_idx],
            ScheduleOrSetpointControl::Control(control) => control.setpnt(timestep),
        };

        match (setpnt, schedule) {
            (None, ScheduleOrSetpointControl::Schedule(schedule)) => {
                // Look ahead for duration of warmup period and use setpoint from
                // start of heating period if found
                let mut setpnt = None;
                for timesteps_ahead in 1..self.timesteps_advstart + 1 {
                    if schedule.len() <= t_idx + timesteps_ahead as usize {
                        // Stop looking ahead if we have reached the end of the schedule
                        break;
                    }

                    let entry = schedule[t_idx + timesteps_ahead as usize];

                    if entry.is_some() {
                        // If heating period starts within duration of warmup period
                        // from now, use setpoint from start of heating period
                        setpnt = entry;
                        break;
                    }
                }

                setpnt
            }
            _ => setpnt,
        }
    }

    pub(crate) fn setpnt(&self, timestep: Timestep) -> (Option<f64>, Option<f64>) {
        // Return setpoint for the current timestep
        let schedule_idx = self.schedule_idx(timestep);
        let setpnt_lower = self.find_setpnt(schedule_idx, timestep, &self.schedule_lower);
        let setpnt_upper = self.find_setpnt(schedule_idx, timestep, &self.schedule_upper);

        if setpnt_lower.is_some() && setpnt_upper.is_some() && setpnt_lower > setpnt_upper {
            panic!("setpnt_lower cannot be greater than setpnt_upper");
        }
        (setpnt_lower, setpnt_upper)
    }

    pub(crate) fn in_required_period(&self, timestep: Timestep) -> bool {
        // Return true if current time is inside specified time for heating/cooling
        let idx = timestep.index;

        let setpnt_lower_is_set = match &self.schedule_lower {
            ScheduleOrSetpointControl::Schedule(schedule_lower) => schedule_lower[idx].is_some(),
            ScheduleOrSetpointControl::Control(control) => {
                control.in_required_period(timestep).is_some_and(|x| x)
            }
        };

        let setpnt_upper_is_set = match &self.schedule_upper {
            ScheduleOrSetpointControl::Schedule(schedule_upper) => schedule_upper[idx].is_some(),
            ScheduleOrSetpointControl::Control(control) => {
                control.in_required_period(timestep).is_some_and(|x| x)
            }
        };

        setpnt_lower_is_set && setpnt_upper_is_set
    }

    // this correlates to python's _is_on
    fn internal_is_on(&self, t_idx: usize, timestep: Timestep) -> bool {
        let setpnt_lower = self.find_setpnt(t_idx, timestep, &self.schedule_lower);
        let setpnt_upper = self.find_setpnt(t_idx, timestep, &self.schedule_upper);

        if setpnt_upper.is_none() {
            return false;
        }
        if setpnt_lower.is_some() {
            return true;
        }

        if t_idx == 0 {
            return false;
        }

        self.internal_is_on(t_idx - 1, timestep)
    }

    pub(crate) fn is_on(&self, timestep: Timestep) -> bool {
        self.internal_is_on(self.schedule_idx(timestep), timestep)
    }
}

/// Some parts of the model take an optional set of control/control_min/control_max controls where
/// control is a `RangeTimeControl`, and control_min/control_max are `ControlSetPoint`s. This enum
/// abstracts the slightly different behaviour at play for each of these variants.
#[derive(Clone, Debug)]
pub(crate) enum CompositeRangeTimeControl {
    Unified(Arc<RangeTimeControl>),
    MinMax {
        control_min: ControlSetPoint,
        control_max: ControlSetPoint,
    },
}

impl CompositeRangeTimeControl {
    pub(crate) fn setpnt(&self, timestep: Timestep) -> (Option<f64>, Option<f64>) {
        match self {
            CompositeRangeTimeControl::Unified(control) => control.setpnt(timestep),
            CompositeRangeTimeControl::MinMax {
                control_min,
                control_max,
            } => (control_min.setpnt(timestep), control_max.setpnt(timestep)),
        }
    }

    pub(crate) fn assume_system_on(&self, timestep: Timestep) -> bool {
        match self {
            CompositeRangeTimeControl::Unified(control) => control.is_on(timestep),
            CompositeRangeTimeControl::MinMax { control_min, .. } => control_min.is_on(timestep),
        }
    }

    pub(crate) fn is_on(&self, timestep: Timestep) -> bool {
        match self {
            CompositeRangeTimeControl::Unified(control) => control.is_on(timestep),
            CompositeRangeTimeControl::MinMax { control_min, .. } => control_min.is_on(timestep),
        }
    }
}

impl From<RangeTimeControl> for CompositeRangeTimeControl {
    fn from(control: RangeTimeControl) -> Self {
        CompositeRangeTimeControl::Unified(Arc::new(control))
    }
}

impl From<Arc<RangeTimeControl>> for CompositeRangeTimeControl {
    fn from(control: Arc<RangeTimeControl>) -> Self {
        CompositeRangeTimeControl::Unified(control)
    }
}

#[derive(Clone, Debug)]
/// An object to model a control with a setpoint which varies per timestep
pub(crate) struct SetpointTimeControl {
    /// list of float values (one entry per hour)
    schedule: Vec<Option<f64>>,
    /// first day of the time series, day of the year, 0 to 365 (single value)
    start_day: u32,
    /// timestep of the time series data, in hours
    time_series_step: f64,
    setpoint_bounds: SetpointBounds,
    /// how long before heating period the system
    /// should switch on, in hours
    timesteps_advstart: u32,
    anticipate_setpoint_change: Option<SetpointChangeDirection>,
    #[cfg(test)]
    dummy_setpnt: Option<Option<f64>>,
}

impl SetpointTimeControl {
    /// Construct a SetpointTimeControl object
    ///
    /// Arguments:
    /// * `schedule` - list of float values (one entry per hour)
    /// * `simulation_time` - reference to SimulationTime object
    /// * `start_day` - first day of the time series, day of the year, 0 to 365 (single value)
    /// * `time_series_step` - timestep of the time series data, in hours
    /// * `setpoint_min` - min setpoint allowed
    /// * `setpoint_max` - max setpoint allowed
    /// * `default_to_max` - if both min and max limits are set but setpoint isn't,
    ///                      whether to default to min (False) or max (True)
    /// * `duration_advanced_start` - how long before heating period the system
    ///                               should switch on, in hours
    /// * `anticipate_setpoint_change` - direction of change in setpoint that advanced start
    //                                       also anticipates once a setpoint is scheduled, if any
    pub(crate) fn new(
        schedule: Vec<Option<f64>>,
        start_day: u32,
        time_series_step: f64,
        setpoint_bounds: Option<SetpointBoundsInput>,
        duration_advanced_start: Option<f64>,
        timestep: f64,
        anticipate_setpoint_change: Option<SetpointChangeDirection>,
    ) -> Self {
        let duration_advanced_start = duration_advanced_start.unwrap_or(0.0);
        Self {
            schedule, // in Python now part of initialising base class (FloatOrNoneTimeControl > BaseTimeControl)
            start_day, // in Python now part of initialising base class (FloatOrNoneTimeControl > BaseTimeControl)
            time_series_step, // in Python now part of initialising base class (FloatOrNoneTimeControl > BaseTimeControl)
            setpoint_bounds: setpoint_bounds.into(),
            timesteps_advstart: (duration_advanced_start / timestep).round() as u32,
            anticipate_setpoint_change,
            #[cfg(test)]
            dummy_setpnt: Default::default(),
        }
    }

    /// Return true if current time is inside specified time for heating/cooling
    ///
    /// (not including timesteps where system is only on due to min or max
    /// setpoint or advanced start)
    pub(crate) fn in_required_period(&self, timestep: Timestep) -> bool {
        let schedule_idx = timestep.time_series_idx(self.start_day, self.time_series_step);
        let setpnt = self.schedule[schedule_idx];
        setpnt.is_some()
    }

    fn is_on_for_timestep_idx(&self, schedule_idx: usize) -> bool {
        let setpnt = self.schedule[schedule_idx];

        if setpnt.is_none() {
            // Look ahead for duration of warmup period: system is on if setpoint
            // is not None heating period if found
            for timesteps_ahead in 1..(self.timesteps_advstart + 1) {
                let timesteps_ahead = timesteps_ahead as usize;
                if self.schedule.len() <= (schedule_idx + timesteps_ahead) {
                    // Stop looking ahead if we have reached the end of the schedule
                    break;
                }
                if self.schedule[schedule_idx + timesteps_ahead].is_some() {
                    // If heating period starts within duration of warmup period
                    // from now, system is on
                    return true;
                }
            }
        }

        // For this type of control, system is always on if min or max are set
        !(setpnt.is_none() && matches!(self.setpoint_bounds, SetpointBounds::NoSetpoints))
    }

    #[cfg(test)]
    pub(crate) fn with_setpnt(mut self, dummy_setpnt_value: Option<f64>) -> Self {
        self.dummy_setpnt.replace(dummy_setpnt_value);

        self
    }

    /// Return setpoint for the current timestep
    pub(crate) fn setpnt(&self, timestep: Timestep) -> Option<f64> {
        // hook for tests
        #[cfg(test)]
        {
            if let Some(dummy_setpnt) = self.dummy_setpnt {
                return dummy_setpnt;
            }
        }

        self.setpnt_for_timestep(timestep, true)
    }

    /// Return the setpoint the schedule requires for the current timestep.
    ///
    /// Unlike setpnt, this excludes advanced start, so it is the setpoint unmet demand is
    /// measured against: a zone brought to a setpoint ahead of time is not short of it.
    /// Outside the required period it is None, since the minimum and maximum setpoints then
    /// apply setbacks rather than a requirement.
    pub(crate) fn setpnt_required(&self, timestep: Timestep) -> Option<f64> {
        if !self.in_required_period(timestep) {
            return None;
        }

        self.setpnt_for_timestep(timestep, false)
    }

    fn setpnt_for_timestep(&self, timestep: Timestep, look_ahead: bool) -> Option<f64> {
        let schedule_idx = timestep.time_series_idx(self.start_day, self.time_series_step);

        let mut setpnt = self.schedule[schedule_idx];

        if look_ahead {
            // Look ahead for duration of warmup period
            for timesteps_ahead in 1..(1 + self.timesteps_advstart) {
                let timesteps_ahead = timesteps_ahead as usize;
                if self.schedule.len() <= (schedule_idx + timesteps_ahead) {
                    break;
                }

                let setpnt_ahead = self.schedule[schedule_idx + timesteps_ahead];
                let setpnt_ahead = if let Some(setpnt_ahead) = setpnt_ahead {
                    setpnt_ahead
                } else {
                    // No setpoint is scheduled then, so there is nothing to anticipate
                    continue;
                };

                setpnt = if let Some(setpnt) = setpnt {
                    match self.anticipate_setpoint_change {
                        None => {
                            // Once there is a setpoint, look no further unless a change is anticipated
                            break;
                        }
                        Some(SetpointChangeDirection::Rising) => Some(setpnt.max(setpnt_ahead)),
                        Some(SetpointChangeDirection::Falling) => Some(setpnt.min(setpnt_ahead)),
                    }
                } else {
                    Some(setpnt_ahead)
                }
            }
        }

        if let Some(mut setpnt_number) = setpnt {
            // if there is a maximum limit, take the lower of this and the schedule value
            if let Some(setpoint_max) = self.setpoint_bounds.setpoint_max() {
                setpnt_number = setpnt_number.min(setpoint_max);
                setpnt = Some(setpnt_number);
            }

            // if there is a minimum limit, take the higher of this and the schedule value
            if let Some(setpoint_min) = self.setpoint_bounds.setpoint_min() {
                setpnt_number = setpnt_number.max(setpoint_min);
                setpnt = Some(setpnt_number);
            }
        } else {
            // if no setpoint value is in the schedule, use the min/max if set
            match self.setpoint_bounds {
                SetpointBounds::NoSetpoints => {}
                SetpointBounds::MaxOnly { setpoint_max } => {
                    setpnt = Some(setpoint_max);
                }
                SetpointBounds::MinOnly { setpoint_min } => {
                    setpnt = Some(setpoint_min);
                }
                SetpointBounds::MinAndMax {
                    setpoint_min,
                    setpoint_max,
                    default_to_max,
                } => {
                    if default_to_max {
                        setpnt = Some(setpoint_max);
                    } else {
                        setpnt = Some(setpoint_min);
                    }
                }
            }
        };

        setpnt
    }

    /// Return true if control will allow system to run
    pub(crate) fn is_on(&self, timestep: Timestep) -> bool {
        let schedule_idx = timestep.time_series_idx(self.start_day, self.time_series_step);

        self.is_on_for_timestep_idx(schedule_idx)
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum SetpointBounds {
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
    NoSetpoints,
}

impl SetpointBounds {
    fn setpoint_max(&self) -> Option<f64> {
        match self {
            Self::MinAndMax { setpoint_max, .. } => Some(*setpoint_max),
            Self::MaxOnly { setpoint_max } => Some(*setpoint_max),
            _ => None,
        }
    }

    fn setpoint_min(&self) -> Option<f64> {
        match self {
            Self::MinAndMax { setpoint_min, .. } => Some(*setpoint_min),
            Self::MinOnly { setpoint_min } => Some(*setpoint_min),
            _ => None,
        }
    }
}

impl From<Option<SetpointBoundsInput>> for SetpointBounds {
    fn from(value: Option<SetpointBoundsInput>) -> Self {
        match value {
            Some(input) => match input {
                SetpointBoundsInput::MinAndMax {
                    setpoint_min,
                    setpoint_max,
                    default_to_max,
                } => Self::MinAndMax {
                    setpoint_min,
                    setpoint_max,
                    default_to_max,
                },
                SetpointBoundsInput::MinOnly { setpoint_min } => Self::MinOnly { setpoint_min },
                SetpointBoundsInput::MaxOnly { setpoint_max } => Self::MaxOnly { setpoint_max },
            },
            None => Self::NoSetpoints,
        }
    }
}

/// An object for managing loadshifting appliances
#[derive(Debug)]
pub(crate) struct SmartApplianceControl {
    appliance_names: Vec<ArcStr>,
    energy_supplies: IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
    battery_states_of_charge: IndexMap<ArcStr, Vec<AtomicF64>>,
    ts_power: IndexMap<ArcStr, Vec<AtomicF64>>,
    ts_step: f64,
    simulation_timestep: f64,
    ts_step_ratio: f64,
    non_appliance_demand_24hr: IndexMap<ArcStr, Vec<AtomicF64>>,
    buffer_length: usize,
}

impl SmartApplianceControl {
    /// Construct a SmartApplianceControl object
    ///
    /// Arguments:
    /// * `power_timeseries` - dictionary of lists containing expected power for appliances
    ///                        for each energy supply, for the entire length of the simulation
    /// * `timeseries_step` - timestep of the power timeseries
    ///                       (not necessarily equal to simulation_time.timestep())
    /// * `simulation_time` - reference to a SimulationTime object
    /// * `non_appliance_demand_24hr` - dictionary of lists containing 24 hour buffers of
    ///                                 demand per end user for each energy supply
    /// * `battery_24hr` - dictionary of lists containing 24 hour buffers of
    ///                    battery state of charge for each energy supply
    /// * `energysupplies` - dictionary of energysupply objects in the simulation
    /// * `appliances` - list of names of all appliance objects in the simulation
    pub(crate) fn new(
        power_timeseries: &IndexMap<ArcStr, Vec<f64>>,
        timeseries_step: f64,
        simulation_time_iterator: &SimulationTimeIterator,
        non_appliance_demand_24hr: IndexMap<ArcStr, Vec<f64>>,
        battery_24hr: SmartApplianceBattery,
        energy_supplies: &IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
        appliance_names: Vec<ArcStr>,
    ) -> anyhow::Result<Self> {
        let energy_supplies: IndexMap<ArcStr, Arc<RwLock<EnergySupply>>> = energy_supplies
            .iter()
            .filter(|(key, _)| power_timeseries.contains_key(key.as_str()))
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        let battery_states_of_charge = energy_supplies
            .iter()
            .filter_map(|(name, supply)| match supply.read().has_battery() {
                Ok(true) => Some(Ok((
                    name.to_owned(),
                    battery_24hr.battery_state_of_charge[name.as_str()]
                        .iter()
                        .map(|x| AtomicF64::new(*x))
                        .collect_vec(),
                ))),
                Ok(false) => None,
                Err(e) => Some(Err(e)),
            })
            .collect::<Result<IndexMap<ArcStr, Vec<AtomicF64>>, _>>()?;

        for energy_supply in energy_supplies.keys() {
            if power_timeseries[energy_supply.as_str()].len() as f64 * timeseries_step
                < simulation_time_iterator.total_steps() as f64
                    * simulation_time_iterator.step_in_hours()
            {
                bail!("ERROR: loadshifting power timeseries shorter than simulation length")
            }
        }
        Ok(Self {
            appliance_names,
            energy_supplies,
            battery_states_of_charge,
            ts_power: power_timeseries.iter().map(|(name, series)| (name.clone(), series.iter().map(|x| AtomicF64::new(*x)).collect_vec())).collect(),
            ts_step: timeseries_step,
            simulation_timestep: simulation_time_iterator.step_in_hours(),
            ts_step_ratio: simulation_time_iterator.step_in_hours() / timeseries_step,
            buffer_length: non_appliance_demand_24hr.clone().first().as_ref().ok_or_else(|| anyhow!("non_appliance_demand_24hr parameter for SmartApplianceControl cannot be empty."))?.1.len(),
            non_appliance_demand_24hr: non_appliance_demand_24hr.clone()
                .into_iter()
                .map(|(key, value)| (key, value.iter().map(|x| AtomicF64::new(*x)).collect_vec()))
                .collect(),
        })
    }

    fn ts_step(&self, t_idx: usize) -> usize {
        // converts index of simulation time to index of demand or weight timeseries
        (self.ts_step_ratio * t_idx as f64).floor() as usize
    }

    /// returns average energy demand from power timeseries over the current simulation timestep
    fn get_ts_demand(&self, energy_supply: &str, t_idx: usize) -> f64 {
        self.ts_power[energy_supply][self.ts_step(t_idx)].load(Ordering::SeqCst)
            / WATTS_PER_KILOWATT as f64
            * self.simulation_timestep
    }

    /// returns the sum of the anticipated appliance demand,
    /// the demand buffer, and the (negative) battery charge
    pub(crate) fn get_demand(&self, t_idx: usize, energy_supply: &str) -> f64 {
        let idx_24hr = t_idx % self.buffer_length;
        let demand = self.get_ts_demand(energy_supply, t_idx)
            + self.non_appliance_demand_24hr[energy_supply][idx_24hr].load(Ordering::SeqCst);

        if self.battery_states_of_charge.contains_key(energy_supply) {
            demand - self.battery_states_of_charge[energy_supply][idx_24hr].load(Ordering::SeqCst)
        } else {
            demand
        }
    }

    pub(crate) fn add_appliance_demand(&self, t_idx: usize, demand: f64, energy_supply: &str) {
        // convert demand from appliance usage event to average power over the demand series timestep
        // and add it to the series
        self.ts_power[energy_supply][self.ts_step(t_idx)].fetch_add(
            demand * WATTS_PER_KILOWATT as f64 / self.ts_step,
            Ordering::SeqCst,
        );

        // update our prediction of battery charge over the next 24 hours
        if self.battery_states_of_charge.contains_key(energy_supply) {
            // TODO consider returning a Result instead
            for battery in self.energy_supplies[energy_supply]
                .read()
                .get_batteries()
                .expect("Expected batteries for energy supply")
            {
                // A battery with no usable capacity (e.g. fully degraded by age) can
                // supply none of this demand, and dividing its predicted charge by a
                // zero max_capacity below would crash.
                if !battery.has_usable_capacity() {
                    continue;
                }

                // if we expect there will be charge in the battery when this demand occurs, assume
                // the battery supplies as much of it as possible
                let idx_24hr = t_idx % self.buffer_length;
                let max_capacity = battery.get_max_capacity();
                let state_of_charge =
                    self.battery_states_of_charge[energy_supply][idx_24hr].load(Ordering::SeqCst);
                let max_discharge =
                    -battery.calculate_max_discharge(state_of_charge / max_capacity) * max_capacity;

                // The predicted charge is energy deliverable at the battery terminals (see
                // update_demand_buffer), and demand is met at the terminals, so the terminal
                // energy supplied is deducted as it is, with no efficiency factor
                let charge_utilised = min_of_2(
                    self.battery_states_of_charge[energy_supply][idx_24hr]
                        .load(Ordering::SeqCst)
                        .max(0.),
                    max_discharge.min(demand),
                );

                // now subtract charge_utilised from the charge stored at every step in the buffer of battery charge.
                // if the battery is already expected to empty at a later time, this will result in the buffer
                // reporting negative charge stored in the battery during the times it is expected to be empty
                // and appliance preferentially not being used at those times
                self.battery_states_of_charge[energy_supply]
                    .iter()
                    .for_each(|x| {
                        x.fetch_sub(charge_utilised, Ordering::SeqCst);
                    });
            }
        }
    }

    pub(crate) fn update_demand_buffer(&self, timestep: Timestep) -> anyhow::Result<()> {
        let t_idx = timestep.index;
        let idx_24hr = t_idx % self.buffer_length;
        for (name, supply) in self.energy_supplies.iter() {
            // total up results for this energy supply but exclude demand from appliances
            // (the demand for which we already know accurately in advance
            // energy generated is negative and if the generation exceeds demand for a given timestep, the total
            // will be negative, and appliance usage events will preferentially be scheduled at that time
            // TODO (from Python) - it is possible to apply a weighting factor to energy generated in the dwelling here
            // (users for whom demand is negative)
            // to make it more or less preferable to use it immediately or export/charge battery
            self.non_appliance_demand_24hr[name.as_str()][idx_24hr].store(
                supply
                    .read()
                    .results_by_end_user_single_step(t_idx)
                    .iter()
                    .filter_map(|(name, user)| {
                        (!self.appliance_names.contains(name)).then_some(user)
                    })
                    .copied()
                    .sum_with_accumulator::<Sum2<_>>(),
                Ordering::SeqCst,
            );

            let supply = supply.read();
            for battery in supply.get_batteries()? {
                // TODO (from Python) communicate with charge control
                self.battery_states_of_charge[name][idx_24hr].fetch_add(
                    battery.get_energy_stored_accessible(timestep)
                        * battery.get_discharge_efficiency(),
                    Ordering::SeqCst,
                );
            }
        }

        Ok(())
    }
}

#[derive(Clone, Debug)]
/// An object to model a control with nested combinations of other control types
pub(crate) struct CombinationTimeControl {
    combinations: ControlCombinations,
    controls: IndexMap<ArcStr, TimeControl>,
}

impl CombinationTimeControl {
    /// Construct a CombinationTimeControl object
    ///
    /// Arguments:
    /// * `combination` - mapping of combination names to combination configurations (read-only)
    /// * `controls` - mapping of control names to control instances (read-only)
    /// * `simulation_time` - reference to SimulationTime object
    pub(crate) fn new(
        combinations: ControlCombinations,
        controls: IndexMap<ArcStr, TimeControl>,
    ) -> anyhow::Result<Self> {
        Self::validate_combinations(&combinations)?;

        // combination controls can't contain other combination controls or we will error during a simulation
        for control in controls.values() {
            if let TimeControl::Combination(_) = control {
                return Err(anyhow!(
                    "CombinationTimeControl can't contain another CombinationTimeControl"
                ));
            }
        }

        Ok(Self {
            combinations,
            controls,
        })
    }

    // Unlike the upstream Python, we want to validate combinations on the way in so they can't fail
    // during a simulation
    // (Add more conditions if possible)
    fn validate_combinations(combinations: &ControlCombinations) -> anyhow::Result<()> {
        for (name, combination) in [("main", &combinations.main)].into_iter().chain(
            combinations
                .references
                .iter()
                .map(|(name, control)| (name.as_str(), control)),
        ) {
            if combination.controls.len() < 2 {
                bail!("Control combination {name} references fewer than two controls");
            }
        }
        Ok(())
    }

    fn evaluate_boolean_operation_is_on(
        &self,
        operation: ControlCombinationOperation,
        control_results: &mut impl ExactSizeIterator<Item = bool>,
    ) -> bool {
        match operation {
            ControlCombinationOperation::And => control_results.all(|x| x),
            ControlCombinationOperation::Or => control_results.any(|x| x),
            ControlCombinationOperation::Xor => control_results.filter(|x| *x).count() % 2 == 1,
            ControlCombinationOperation::Not => {
                if control_results.len() != 1 {
                    unreachable!()
                }
                !control_results
                    .next()
                    .expect("Expected control results to have count of 1")
            }
            _ => unreachable!(),
        }
    }

    /// Evaluate a single control
    fn evaluate_control_is_on(&self, control_name: &str, simtime: Timestep) -> bool {
        let control = &self.controls[control_name];
        control.is_on(simtime)
    }

    /// Evaluate a combination of controls
    fn evaluate_combination_is_on(&self, combination_name: &str, simtime: Timestep) -> bool {
        let combination = &self.combinations[combination_name];
        let ControlCombination {
            operation,
            controls,
        } = combination;

        let mut results = controls.iter().map(|control| {
            if self.combinations.contains_key(control) {
                // If the control is a combination, recursively evaluate it
                // Infinite recursion has been avoided by adding checks during control object creation
                self.evaluate_combination_is_on(control, simtime)
            } else {
                // Otherwise, evaluate a single control
                self.evaluate_control_is_on(control, simtime)
            }
        });
        match operation {
            ControlCombinationOperation::And
            | ControlCombinationOperation::Or
            | ControlCombinationOperation::Xor
            | ControlCombinationOperation::Not => {
                self.evaluate_boolean_operation_is_on(*operation, &mut results)
            }
            ControlCombinationOperation::Max
            | ControlCombinationOperation::Min
            | ControlCombinationOperation::Mean => results.any(|x| x),
        }
    }

    /// Evaluate a single control
    fn evaluate_control_in_req_period(&self, control_name: &str, simtime: Timestep) -> bool {
        let control = &self.controls[control_name];
        match control {
            TimeControl::OnOff(c) => c.is_on(simtime),
            TimeControl::OnOffCostMinimising(c) => c.is_on(simtime),
            TimeControl::Setpoint(c) => c.in_required_period(simtime),
            TimeControl::Combination(_) => {
                unreachable!("CombinationTimeControl can't contain another CombinationTimeControl")
            }
            TimeControl::Charge(c) => c.is_on(simtime),
        }
    }

    /// This function processes a combination of control elements applying boolean logic (AND, OR, XOR, etc.) to their evaluation results.
    /// It checks the type of controls , validates allowed combinations and returns the evaluation result based on the specified operation.
    /// Unsupported combinations or operations raise an error.
    fn evaluate_combination_in_req_period(
        &self,
        combination_name: &str,
        simtime: Timestep,
    ) -> anyhow::Result<bool> {
        let combination = &self.combinations[combination_name];
        let ControlCombination {
            operation,
            controls,
        } = combination;

        let has_on_off = AtomicBool::new(false);
        let has_setpoint = AtomicBool::new(false);

        let results = controls.iter().map(|control| {
            anyhow::Ok(if self.combinations.contains_key(control) {
                self.evaluate_combination_in_req_period(control, simtime)?
            } else {
                // Track the types of controls for logic enforcement
                match &self.controls[control] {
                    TimeControl::OnOff(_)
                    | TimeControl::Charge(_)
                    | TimeControl::OnOffCostMinimising(_) => {
                        has_on_off.store(true, Ordering::SeqCst);
                    }
                    TimeControl::Setpoint(_) => {
                        has_setpoint.store(true, Ordering::SeqCst);
                    }
                    _ => unreachable!("CombinationTimeControl only combined OnOffTime, Charge, OnOffMinimisingTime or SetpointTime controls"),
                }
                self.evaluate_control_in_req_period(control, simtime)
            })
        }).collect::<Result<Vec<_>, _>>()?; // need to collect the iterator here so has_* variables are populated

        // Ensure valid combinations
        Ok(
            match (
                has_on_off.load(Ordering::SeqCst),
                has_setpoint.load(Ordering::SeqCst),
            ) {
                (true, true) => {
                    if !matches!(operation, ControlCombinationOperation::And) {
                        bail!("OnOff + Setpoint combination in_req_period() only supports the AND operation")
                    }
                    // Combine results using AND for OnOff + Setpoint combination
                    results
                        .into_iter().all(|x| x)
                }
                (true, false) => {
                    bail!(
                        "OnOff + OnOff combination is not applicable for in_req_period() operation"
                    )
                }
                (false, true) => {
                    // Apply operations for Setpoint + Setpoint combinations based on the operation
                    let mut results = results.into_iter();
                    match operation {
                        ControlCombinationOperation::And => {
                            results.all(|x| x)
                        }
                        ControlCombinationOperation::Or => {
                            results.any(|x| x)
                        }
                        ControlCombinationOperation::Xor => {
                            // XOR is true if exactly one result is true
                            results.filter(|x| *x).count() == 1
                        }
                        ControlCombinationOperation::Max | ControlCombinationOperation::Min | ControlCombinationOperation::Mean => {
                            // MAX/MIN/MEAN are numeric operations for setpoints.
                            // In boolean context (in_required_period), use OR logic:
                            // "is any of the combined controls in its required period?"
                            results.any(|x| x)
                        },
                        _ => {
                            bail!("Unsupported combination operation encountered ('{operation:?}')")
                        }
                    }
                }
                _ => bail!("Invalid combination of controls encountered. No OnOff or Setpoint in in_req_period()"),
            },
        )
    }

    /// Evaluate a single control
    fn evaluate_control_setpnt(
        &self,
        control_name: &str,
        required: bool,
        simtime: Timestep,
    ) -> SetpointOrBoolean {
        let control = &self.controls[control_name];
        match control {
            TimeControl::OnOff(c) => c.is_on(simtime).into(),
            TimeControl::OnOffCostMinimising(c) => c.is_on(simtime).into(),
            TimeControl::Charge(c) => c.is_on(simtime).into(),
            TimeControl::Setpoint(c) => if required { c.setpnt_required(simtime).into() } else { c.setpnt(simtime).into() },
            _ => unreachable!("CombinationTimeControl only combined OnOffTime, Charge, OnOffMinimisingTime or SetpointTime controls"),
        }
    }

    /// Evaluate a combination of controls
    fn evaluate_combination_setpnt(
        &self,
        combination_name: &str,
        required: Option<bool>,
        simtime: Timestep,
    ) -> anyhow::Result<SetpointOrBoolean> {
        let required = required.unwrap_or(false);

        let combination = &self.combinations[combination_name];
        let ControlCombination {
            operation,
            controls,
        } = combination;

        let has_on_off = AtomicBool::new(false);
        let has_setpoint = AtomicBool::new(false);

        let results = controls
            .iter()
            .map(|control_name| {
                Ok(if self.combinations.contains_key(control_name) {
                    self.evaluate_combination_setpnt(control_name, required.into(), simtime)?
                } else {
                    // Track the types of controls for logic enforcement
                    match &self.controls.get(control_name).ok_or_else(|| anyhow!("Control '{control_name}' not found"))? {
                        TimeControl::OnOff(_)
                        | TimeControl::Charge(_)
                        | TimeControl::OnOffCostMinimising(_) => {
                            has_on_off.store(true, Ordering::SeqCst);
                        }
                        TimeControl::Setpoint(_) => {
                            has_setpoint.store(true, Ordering::SeqCst);
                        }
                        _ => unreachable!("CombinationTimeControl only combined OnOffTime, Charge, OnOffMinimisingTime or SetpointTime controls"),
                    }
                    self.evaluate_control_setpnt(control_name, required, simtime)
                })
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        // Check a setpnt result is available from previous combination
        if results.iter().any(|x| {
            matches!(
                x,
                SetpointOrBoolean::Setpoint(Some(_)) | SetpointOrBoolean::Boolean(_)
            )
        }) {
            has_setpoint.store(true, Ordering::SeqCst);
        }

        // Ensure valid combinations
        Ok(
            match (
                has_on_off.load(Ordering::SeqCst),
                has_setpoint.load(Ordering::SeqCst),
            ) {
                (true, true) => {
                    if matches!(operation, ControlCombinationOperation::And) {
                        let setpnt_value: Vec<Option<f64>> = results
                            .iter()
                            .filter_map(|x| {
                                if let SetpointOrBoolean::Setpoint(t) = x {
                                    Some(*t)
                                } else {
                                    None
                                }
                            })
                            .collect_vec();
                        let bool_value = results
                            .iter()
                            .filter_map(|x| {
                                if let SetpointOrBoolean::Boolean(b) = x {
                                    Some(b)
                                } else {
                                    None
                                }
                            })
                            .collect_vec();
                        if setpnt_value.len() != 1 {
                            bail!("Exactly one setpoint required in AND operation involving setpoint control")
                        }
                        SetpointOrBoolean::Setpoint(if bool_value.into_iter().all(|x| *x) {
                            *setpnt_value.first().ok_or_else(|| anyhow!("No setpoint values available when performing combination of controls"))?
                        } else {
                            None
                        })
                    } else {
                        bail!(
                            "OnOff + Setpoint combination setpnt() only supports the AND operation"
                        )
                    }
                }
                (true, false) => {
                    bail!("OnOff + OnOff combination is not applicable for setpnt() operation")
                }
                (false, false) => bail!("No OnOff or Setpoint in in_req_period()"),
                (false, true) => {
                    if required
                        && matches!(
                            operation,
                            ControlCombinationOperation::Max
                                | ControlCombinationOperation::Min
                                | ControlCombinationOperation::Mean
                        )
                    {
                        // A member outside its required period requires no setpoint, so there is no
                        // requirement if no member requires one. Where only some do, the members have
                        // different required periods, and the setpoint they aim at may come from advanced
                        // start or a setback on a member that requires none, so such a combination is
                        // refused rather than given a requirement it does not aim at
                        if results
                            .iter()
                            .all(|r| matches!(r, SetpointOrBoolean::Setpoint(None)))
                        {
                            return Ok(SetpointOrBoolean::Setpoint(None));
                        }
                        if results
                            .iter()
                            .any(|r| matches!(r, SetpointOrBoolean::Setpoint(None)))
                        {
                            bail!("Setpoint controls combined by {operation} in {combination_name} have different required periods. Combine their schedules into a single setpoint control instead");
                        }
                    }

                    // Apply operations for Setpoint + Setpoint combinations based on the operation
                    match operation {
                        ControlCombinationOperation::Max => {
                            *fallible_max_by(results.iter(), |a, b| {
                                Ok(if let (
                                    SetpointOrBoolean::Setpoint(Some(a)),
                                    SetpointOrBoolean::Setpoint(Some(b)),
                                ) = (a, b)
                                {
                                    a.total_cmp(b)
                                } else {
                                    bail!("Setpoint controls that are combined cannot have null values")
                                })
                            })?.expect("Results not expected to be empty")
                        }
                        ControlCombinationOperation::Min => {
                            *fallible_max_by(results.iter(), |a, b| {
                                Ok(if let (
                                    SetpointOrBoolean::Setpoint(Some(a)),
                                    SetpointOrBoolean::Setpoint(Some(b)),
                                ) = (a, b)
                                {
                                    a.total_cmp(b).reverse()
                                } else {
                                    bail!("Setpoint controls that are combined cannot have null values")
                                })
                            })?.expect("Results not expected to be empty")
                        }
                        ControlCombinationOperation::Mean => {
                            let results_sum = results
                                .iter()
                                .filter_map(|x| {
                                    if let SetpointOrBoolean::Setpoint(Some(t)) = x {
                                        Some(*t)
                                    } else {
                                        None
                                    }
                                }).sum_with_accumulator::<Sum2<_>>();

                            // Return the arithmetic mean of the combined setpoint values
                            SetpointOrBoolean::Setpoint(Some(results_sum / results.len() as f64))
                        }
                        _ => {
                            bail!("Unsupported combination operation encountered ('{operation:?}')")
                        }
                    }
                }
            },
        )
    }

    #[cfg(test)]
    fn evaluate_control_target_charge(
        &self,
        control_name: &str,
        simtime: Timestep,
        temp_air: Option<f64>,
    ) -> Option<f64> {
        let control = &self.controls[control_name];

        if let TimeControl::Charge(c) = control {
            Some(c.target_charge(simtime, temp_air))
        } else {
            None
        }
    }

    /// Evaluate the combination for target charge
    #[cfg(test)]
    fn evaluate_combination_target_charge(
        &self,
        combination_name: &str,
        simtime: Timestep,
        temp_air: Option<f64>,
    ) -> anyhow::Result<f64> {
        let combination = &self.combinations[combination_name];
        let ControlCombination { controls, .. } = combination;

        let results = controls
            .iter()
            .map(|control_name| {
                Ok(if self.combinations.contains_key(control_name) {
                    // If the control is a combination, recursively evaluate it
                    // Infinite recursion has been avoided by adding checks during control object creation
                    Some(self.evaluate_combination_target_charge(
                        control_name,
                        simtime,
                        temp_air,
                    )?)
                } else {
                    self.evaluate_control_target_charge(control_name, simtime, temp_air)
                })
            })
            .collect::<anyhow::Result<Vec<_>>>()?;

        Ok(if results.iter().all(Option::is_none) {
            bail!("Requires atleast one ChargeControl object in combination to determine target charge")
        } else if results.iter().filter_map(|&x| x).sum::<f64>() > 1. {
            bail!("CombinationControl cannot have more than one ChargeControl object to determine target charge")
        } else {
            results
                .iter()
                .filter_map(|&x| x)
                .next()
                .ok_or_else(|| anyhow!("Combination was expected not to be empty"))?
        })
    }

    #[cfg(test)]
    fn target_charge(&self, timestep: Timestep, temp_air: Option<f64>) -> anyhow::Result<f64> {
        self.evaluate_combination_target_charge(MAIN_REFERENCE, timestep, temp_air)
    }

    #[cfg(test)]
    fn set_combinations(&mut self, combinations: ControlCombinations) {
        self.combinations = combinations;
    }

    #[cfg(test)]
    fn set_controls(&mut self, controls: IndexMap<ArcStr, TimeControl>) {
        self.controls = controls;
    }

    pub(crate) fn in_required_period(&self, simtime: Timestep) -> Option<bool> {
        self.evaluate_combination_in_req_period(MAIN_REFERENCE, simtime)
            .ok()
    }

    pub(crate) fn setpnt(&self, timestep: Timestep) -> Option<f64> {
        self.evaluate_combination_setpnt("main", false.into(), timestep)
            .ok()
            .and_then(|x| {
                if let SetpointOrBoolean::Setpoint(Some(x)) = x {
                    Some(x)
                } else {
                    None
                }
            })
    }

    pub(crate) fn setpnt_required(&self, timestep: Timestep) -> Option<f64> {
        self.evaluate_combination_setpnt("main", true.into(), timestep)
            .ok()
            .and_then(|x| {
                if let SetpointOrBoolean::Setpoint(Some(x)) = x {
                    Some(x)
                } else {
                    None
                }
            })
    }

    pub(crate) fn is_on(&self, timestep: Timestep) -> bool {
        self.evaluate_combination_is_on(MAIN_REFERENCE, timestep)
    }
}

#[cfg(test)]
#[derive(Copy, Clone, Debug, Default)]
/// A mock control implementation that allows setting canned responses for common control methods.
pub(crate) struct MockControl {
    canned_setpnt: Option<f64>,
    canned_is_on: Option<bool>,
    canned_in_req_period: Option<bool>,
}

#[cfg(test)]
impl MockControl {
    pub(crate) fn new(
        canned_setpnt: Option<f64>,
        canned_is_on: Option<bool>,
        canned_in_req_period: Option<bool>,
    ) -> Self {
        Self {
            canned_setpnt,
            canned_is_on,
            canned_in_req_period,
        }
    }

    pub(crate) fn with_setpnt(setpnt: Option<f64>) -> Self {
        Self {
            canned_setpnt: setpnt,
            ..Default::default()
        }
    }

    pub(crate) fn with_is_on(is_on: bool) -> Self {
        Self {
            canned_is_on: Some(is_on),
            ..Default::default()
        }
    }

    pub(crate) fn in_required_period(&self, _timestep: Timestep) -> Option<bool> {
        None
    }

    pub(crate) fn is_on(&self, _timestep: Timestep) -> bool {
        if let Some(is_on) = self.canned_is_on {
            is_on
        } else {
            unreachable!("it's expected that any use of MockControl where is_on was called would have a value set on it")
        }
    }

    pub(crate) fn setpnt(&self, _timestep: Timestep) -> Option<f64> {
        self.canned_setpnt
    }

    pub(crate) fn setpnt_required(&self, timestep: Timestep) -> Option<f64> {
        self.setpnt(timestep)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum SetpointOrBoolean {
    Setpoint(Option<f64>),
    Boolean(bool),
}

impl From<f64> for SetpointOrBoolean {
    fn from(t: f64) -> Self {
        SetpointOrBoolean::Setpoint(Some(t))
    }
}

impl From<Option<f64>> for SetpointOrBoolean {
    fn from(t: Option<f64>) -> Self {
        SetpointOrBoolean::Setpoint(t)
    }
}

impl From<bool> for SetpointOrBoolean {
    fn from(b: bool) -> Self {
        SetpointOrBoolean::Boolean(b)
    }
}

// utility functions to assist with comparing setpoint values where the comparisons are fallible
// (because NULLs are implicitly not permitted in combination controls, but may be encountered)

fn fallible_max_by<T, F, E>(iter: impl Iterator<Item = T>, mut compare: F) -> Result<Option<T>, E>
where
    F: FnMut(&T, &T) -> Result<std::cmp::Ordering, E>,
{
    try_reduce(iter, |a, b| match compare(&a, &b)? {
        std::cmp::Ordering::Greater | std::cmp::Ordering::Equal => Ok(a),
        std::cmp::Ordering::Less => Ok(b),
    })
}

fn try_reduce<T, F, E>(mut iter: impl Iterator<Item = T>, mut f: F) -> Result<Option<T>, E>
where
    F: FnMut(T, T) -> Result<T, E>,
{
    let mut acc = match iter.next() {
        Some(value) => value,
        None => return Ok(None),
    };

    for item in iter {
        acc = f(acc, item)?;
    }

    Ok(Some(acc))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::external_conditions::{DaylightSavingsConfig, ExternalConditions};
    use crate::core::simulation_time::{SimulationTime, SimulationTimeIterator};
    use crate::corpus::external_air_temp_with_offset_fn;
    use rstest::*;
    use serde_json::json;

    #[fixture]
    fn simulation_time() -> SimulationTimeIterator {
        SimulationTime::new(0.0, 8.0, 1.0).iter()
    }

    mod test_on_off_time_control {
        use super::*;
        use pretty_assertions::assert_eq;

        #[test]
        fn test_is_on() {
            let simulation_time_iterator = SimulationTime::new(0.0, 8.0, 1.0).iter();
            let schedule = [true, false, true, true, false, true, false, false];
            let time_control =
                OnOffTimeControl::new(schedule.iter().map(|&v| Some(v)).collect_vec(), 0, 1.0);

            for iteration in simulation_time_iterator {
                assert_eq!(time_control.is_on(iteration), schedule[iteration.index]);
            }
        }
    }

    mod test_on_off_cost_minimising_time_control {
        use super::*;

        #[fixture]
        fn simulation_time() -> SimulationTimeIterator {
            SimulationTime::new(0.0, 48.0, 1.0).iter()
        }

        #[rstest]
        fn test_init_invalid_schedule_length(simulation_time: SimulationTimeIterator) {
            let cost_schedule = [vec![5.0; 7], vec![10.0; 2], vec![7.5; 8], vec![15.0; 6]]
                .to_vec()
                .concat();
            let cost_schedule = [&cost_schedule[..], &cost_schedule[..]].concat();
            let control =
                OnOffCostMinimisingTimeControl::new(cost_schedule, &simulation_time, 0, 1.0, 12.0);
            assert!(control.is_err());
        }

        #[rstest]
        fn test_is_on(simulation_time: SimulationTimeIterator) {
            let schedule = [
                vec![5.0; 7],
                vec![10.0; 2],
                vec![7.5; 8],
                vec![15.0; 6],
                vec![5.0],
            ]
            .to_vec()
            .concat();
            let schedule = [&schedule[..], &schedule[..]].concat();
            let cost_minimising_ctrl =
                OnOffCostMinimisingTimeControl::new(schedule, &simulation_time, 0, 1.0, 12.0)
                    .unwrap();

            let resulting_schedule = [
                vec![true; 7],
                vec![false; 2],
                vec![true; 4],
                vec![false; 4],
                vec![false; 6],
                vec![true],
            ]
            .to_vec()
            .concat();
            let resulting_schedule = [&resulting_schedule[..], &resulting_schedule[..]].concat();
            let simulation_time_iterator = SimulationTime::new(0.0, 48.0, 1.0).iter();
            for iteration in simulation_time_iterator {
                pretty_assertions::assert_eq!(
                    cost_minimising_ctrl.is_on(iteration),
                    resulting_schedule[iteration.index]
                );
            }
        }
    }

    mod test_setpoint_time_control {
        use super::*;
        use ordered_float::OrderedFloat;
        use pretty_assertions::assert_eq;
        use std::collections::HashMap;

        #[fixture]
        fn simulation_time_iterator() -> SimulationTimeIterator {
            SimulationTime::new(0.0, 8.0, 1.0).iter()
        }
        fn default_schedule() -> Vec<Option<f64>> {
            vec![
                Some(21.0),
                None,
                None,
                Some(21.0),
                None,
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ]
        }

        fn create_time_control(
            schedule: Option<Vec<Option<f64>>>,
            setpoint_bounds: Option<SetpointBoundsInput>,
            duration_advanced_start: Option<f64>,
        ) -> SetpointTimeControl {
            let schedule = schedule.unwrap_or(default_schedule());
            SetpointTimeControl::new(
                schedule,
                0,
                1.,
                setpoint_bounds,
                duration_advanced_start,
                1., // simulation_time.step_in_hours()
                None,
            )
        }

        #[fixture]
        fn time_control() -> SetpointTimeControl {
            create_time_control(None, None, None)
        }

        #[fixture]
        fn time_control_min() -> SetpointTimeControl {
            let setpoint_bounds = SetpointBoundsInput::MinOnly { setpoint_min: 16. };
            create_time_control(None, Some(setpoint_bounds), None)
        }

        #[fixture]
        fn time_control_max() -> SetpointTimeControl {
            let setpoint_bounds = SetpointBoundsInput::MaxOnly { setpoint_max: 24. };
            create_time_control(None, Some(setpoint_bounds), None)
        }

        #[fixture]
        fn time_control_min_max() -> SetpointTimeControl {
            let setpoint_bounds = SetpointBoundsInput::MinAndMax {
                setpoint_min: 16.,
                setpoint_max: 24.,
                default_to_max: false,
            };
            create_time_control(None, Some(setpoint_bounds), None)
        }

        #[fixture]
        fn time_control_advstart() -> SetpointTimeControl {
            create_time_control(None, None, Some(1.))
        }

        #[fixture]
        fn time_control_advstart_min_max() -> SetpointTimeControl {
            let setpoint_bounds = SetpointBoundsInput::MinAndMax {
                setpoint_min: 16.,
                setpoint_max: 24.,
                default_to_max: false,
            };
            create_time_control(None, Some(setpoint_bounds), Some(1.))
        }

        #[rstest]
        fn test_in_required_period(
            simulation_time_iterator: SimulationTimeIterator,
            time_control: SetpointTimeControl,
            time_control_min: SetpointTimeControl,
            time_control_max: SetpointTimeControl,
            time_control_min_max: SetpointTimeControl,
            time_control_advstart: SetpointTimeControl,
            time_control_advstart_min_max: SetpointTimeControl,
        ) {
            let expected = [true, false, false, true, false, true, true, true];
            for t_it in simulation_time_iterator {
                assert_eq!(
                    time_control.in_required_period(t_it),
                    expected[t_it.index],
                    "incorrect in_required_period value returned for control with no min or max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_min.in_required_period(t_it),
                    expected[t_it.index],
                    "incorrect in_required_period value returned for control with min set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_max.in_required_period(t_it),
                    expected[t_it.index],
                    "incorrect in_required_period value returned for control with max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_min_max.in_required_period(t_it),
                    expected[t_it.index],
                    "incorrect in_required_period value returned for control with min and max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_advstart.in_required_period(t_it),
                    expected[t_it.index],
                    "incorrect in_required_period value returned for control with advanced start, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_advstart_min_max.in_required_period(t_it),
                    expected[t_it.index],
                    "incorrect in_required_period value returned for control with advanced start, iteration {}",
                    t_it.index + 1
                );
            }
        }

        #[rstest]
        fn test_is_on(
            simulation_time_iterator: SimulationTimeIterator,
            time_control: SetpointTimeControl,
            time_control_min: SetpointTimeControl,
            time_control_max: SetpointTimeControl,
            time_control_min_max: SetpointTimeControl,
            time_control_advstart: SetpointTimeControl,
            time_control_advstart_min_max: SetpointTimeControl,
        ) {
            for t_it in simulation_time_iterator {
                assert_eq!(time_control.is_on(t_it),
                           [true, false, false, true, false, true, true, true][t_it.index],
                           "incorrect is_on value returned for control with no min or max set, iteration {}",
                           t_it.index + 1 );
                assert_eq!(
                    time_control_min.is_on(t_it),
                    true, // Should always be true for this type of control
                    "incorrect is_on value returned for control with min set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_max.is_on(t_it),
                    true, // Should always be true for this type of control
                    "incorrect is_on value returned for control with max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_min_max.is_on(t_it),
                    true, // Should always be true for this type of control
                    "incorrect is_on value returned for control with min and max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_advstart.is_on(t_it),
                    [true, false, true, true, true, true, true, true][t_it.index],
                    "incorrect is_on value returned for control with advanced start, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_advstart_min_max.is_on(t_it),
                    true,
                    "incorrect is_on value returned for control with advanced start and min/max, iteration {}",
                    t_it.index + 1
                );
            }
        }

        #[rstest]
        fn test_is_on_lookahead(simulation_time_iterator: SimulationTimeIterator) {
            let schedule = vec![None; 24];
            let control = create_time_control(Some(schedule), None, Some(30.));
            assert!(!control.is_on(simulation_time_iterator.current_iteration()));

            let schedule = vec![Some(20.); 24];
            let control = create_time_control(Some(schedule), None, None);
            assert!(control.is_on(simulation_time_iterator.current_iteration()));
        }

        #[rstest]
        fn test_setpnt(
            time_control: SetpointTimeControl,
            time_control_min: SetpointTimeControl,
            time_control_max: SetpointTimeControl,
            time_control_min_max: SetpointTimeControl,
            time_control_advstart: SetpointTimeControl,
            time_control_advstart_min_max: SetpointTimeControl,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let results_min: [Option<f64>; 8] = [
                Some(21.0),
                Some(16.0),
                Some(16.0),
                Some(21.0),
                Some(16.0),
                Some(21.0),
                Some(25.0),
                Some(16.0),
            ];
            let results_max: [Option<f64>; 8] = [
                Some(21.0),
                Some(24.0),
                Some(24.0),
                Some(21.0),
                Some(24.0),
                Some(21.0),
                Some(24.0),
                Some(15.0),
            ];
            let results_minmax: [Option<f64>; 8] = [
                Some(21.0),
                Some(16.0),
                Some(16.0),
                Some(21.0),
                Some(16.0),
                Some(21.0),
                Some(24.0),
                Some(16.0),
            ];
            let results_advstart: [Option<f64>; 8] = [
                Some(21.0),
                None,
                Some(21.0),
                Some(21.0),
                Some(21.0),
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ];
            let results_advstart_minmax: [Option<f64>; 8] = [
                Some(21.0),
                Some(16.0),
                Some(21.0),
                Some(21.0),
                Some(21.0),
                Some(21.0),
                Some(24.0),
                Some(16.0),
            ];
            for t_it in simulation_time_iterator {
                assert_eq!(
                    time_control.setpnt(t_it),
                    default_schedule()[t_it.index],
                    "incorrect schedule returned for control with no min or max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_min.setpnt(t_it),
                    results_min[t_it.index],
                    "incorrect schedule returned for control with min set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_max.setpnt(t_it),
                    results_max[t_it.index],
                    "incorrect schedule returned for control with max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_min_max.setpnt(t_it),
                    results_minmax[t_it.index],
                    "incorrect schedule returned for control with min and max set, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_advstart.setpnt(t_it),
                    results_advstart[t_it.index],
                    "incorrect schedule returned for control with advanced start, iteration {}",
                    t_it.index + 1
                );
                assert_eq!(
                    time_control_advstart_min_max.setpnt(t_it),
                    results_advstart_minmax[t_it.index],
                    "incorrect schedule returned for control with advanced start and min and max set, iteration {}",
                    t_it.index + 1
                );

                // The required setpoint excludes advanced start, and is None outside the
                // required period, where the min and max apply setbacks
                assert_eq!(
                    time_control_advstart.setpnt_required(t_it),
                    default_schedule()[t_it.index]
                );
                assert_eq!(
                    time_control_advstart_min_max.setpnt_required(t_it),
                    [
                        Some(21.0),
                        None,
                        None,
                        Some(21.0),
                        None,
                        Some(21.0),
                        Some(24.0),
                        Some(16.0)
                    ][t_it.index]
                );
            }
        }

        #[rstest]
        fn test_setpnt_lookahead(simulation_time_iterator: SimulationTimeIterator) {
            let schedule = vec![None; 24];
            let control = create_time_control(Some(schedule), None, Some(30.));
            assert!(control
                .setpnt(simulation_time_iterator.current_iteration())
                .is_none());

            let schedule = vec![Some(20.); 24];
            let control = create_time_control(Some(schedule), None, Some(30.));
            assert_eq!(
                control
                    .setpnt(simulation_time_iterator.current_iteration())
                    .unwrap(),
                20.
            );
        }

        #[rstest]
        /// Test that advanced start anticipates a change in setpoint once one is scheduled
        ///
        /// Only in the direction the control anticipates, if any, and across a gap in the
        /// schedule as well as within a scheduled period. The required setpoint follows the
        /// schedule throughout.
        fn test_setpnt_lookahead_within_scheduled_period() {
            let schedules: HashMap<&'static str, Vec<Option<f64>>> = [
                (
                    "rise and fall",
                    vec![
                        None,
                        Some(18.0),
                        Some(18.0),
                        Some(18.0),
                        Some(21.0),
                        Some(21.0),
                        Some(19.0),
                        None,
                        Some(22.0),
                        Some(22.0),
                    ],
                ),
                ("rise at start", vec![None, None, Some(18.0), Some(21.0)]),
            ]
            .into();

            type Cases = IndexMap<
                (
                    &'static str,
                    OrderedFloat<f64>,
                    Option<SetpointChangeDirection>,
                ),
                Vec<Option<f64>>,
            >;

            let cases: Cases = [
                // Moved to the higher setpoint up to two hours before a rise, including one after a
                // gap in the schedule, but not before a fall
                (
                    (
                        "rise and fall",
                        OrderedFloat(2.0),
                        SetpointChangeDirection::Rising.into(),
                    ),
                    [18.0, 18.0, 21.0, 21.0, 21.0, 21.0, 22.0, 22.0, 22.0, 22.0]
                        .map(Some)
                        .to_vec(),
                ),
                // Moved to the lower setpoint up to two hours before a fall, but not before a rise
                (
                    (
                        "rise and fall",
                        OrderedFloat(2.0),
                        SetpointChangeDirection::Falling.into(),
                    ),
                    [18.0, 18.0, 18.0, 18.0, 19.0, 19.0, 19.0, 22.0, 22.0, 22.0]
                        .map(Some)
                        .to_vec(),
                ),
                // Without anticipation, moved only ahead of the start of a scheduled period
                (
                    ("rise and fall", OrderedFloat(2.0), None),
                    [18.0, 18.0, 18.0, 18.0, 21.0, 21.0, 19.0, 22.0, 22.0, 22.0]
                        .map(Some)
                        .to_vec(),
                ),
                // No look-ahead without advanced start
                (
                    (
                        "rise and fall",
                        OrderedFloat(0.0),
                        SetpointChangeDirection::Rising.into(),
                    ),
                    schedules["rise and fall"].clone(),
                ),
                // A rise within two hours is anticipated from before the scheduled period starts
                (
                    (
                        "rise at start",
                        OrderedFloat(2.0),
                        SetpointChangeDirection::Rising.into(),
                    ),
                    [18.0, 21.0, 21.0, 21.0].map(Some).to_vec(),
                ),
                (
                    ("rise at start", OrderedFloat(2.0), None),
                    [18.0, 18.0, 18.0, 21.0].map(Some).to_vec(),
                ),
            ]
            .into();

            for ((schedule_name, duration_advanced_start, change), expected) in cases {
                let schedule = schedules[schedule_name].clone();
                let simtime = SimulationTime::new(0., schedule.len() as f64, 1.);
                let control = SetpointTimeControl::new(
                    schedule.clone(),
                    0,
                    1.,
                    None,
                    duration_advanced_start.0.into(),
                    simtime.step,
                    change,
                );
                for (t_idx, t_it) in simtime.iter().enumerate() {
                    assert_eq!(control.setpnt(t_it), expected[t_idx]);
                    assert_eq!(control.setpnt_required(t_it), schedule[t_idx]);
                    assert_eq!(control.in_required_period(t_it), schedule[t_idx].is_some());
                }
            }
        }

        #[rstest]
        fn test_setpnt_minmax(simulation_time_iterator: SimulationTimeIterator) {
            let schedule = vec![None; 24];
            let control = create_time_control(
                Some(schedule.clone()),
                SetpointBoundsInput::MinOnly { setpoint_min: 10. }.into(),
                None,
            );
            assert_eq!(
                control
                    .setpnt(simulation_time_iterator.current_iteration())
                    .unwrap(),
                10.
            );

            // skip assertion as not possible to replicate (Rust is more prescriptive here, so not a problem)

            let control = create_time_control(
                Some(schedule.clone()),
                SetpointBoundsInput::MinAndMax {
                    setpoint_min: 10.,
                    setpoint_max: 20.,
                    default_to_max: true,
                }
                .into(),
                Some(30.),
            );
            assert_eq!(
                control
                    .setpnt(simulation_time_iterator.current_iteration())
                    .unwrap(),
                20.
            );

            let control = create_time_control(
                Some(schedule.clone()),
                SetpointBoundsInput::MinAndMax {
                    setpoint_min: 10.,
                    setpoint_max: 20.,
                    default_to_max: false,
                }
                .into(),
                Some(30.),
            );
            assert_eq!(
                control
                    .setpnt(simulation_time_iterator.current_iteration())
                    .unwrap(),
                10.
            );
        }
    }

    mod test_range_time_control {
        use super::*;

        #[fixture]
        fn simulation_time() -> SimulationTime {
            SimulationTime::new(0., 8., 1.)
        }

        #[fixture]
        fn simulation_time_iterator() -> SimulationTimeIterator {
            simulation_time().iter()
        }

        fn schedule_lower() -> ScheduleOrSetpointControl {
            vec![
                Some(21.0),
                None,
                None,
                Some(21.0),
                None,
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ]
            .into()
        }

        fn schedule_upper() -> ScheduleOrSetpointControl {
            vec![
                Some(25.0),
                None,
                None,
                Some(25.0),
                None,
                Some(25.0),
                Some(27.0),
                Some(17.0),
            ]
            .into()
        }

        fn create_range_time_control(
            simulation_time: SimulationTime,
            schedule_lower: impl Into<ScheduleOrSetpointControl>,
            schedule_upper: impl Into<ScheduleOrSetpointControl>,
            duration_advanced_start: Option<f64>,
        ) -> RangeTimeControl {
            RangeTimeControl::new(
                schedule_lower,
                schedule_upper,
                simulation_time.step,
                0,
                1.,
                duration_advanced_start,
            )
            .unwrap()
        }

        #[rstest]
        fn test_init_invalid_schedules() {
            // Test that it raises an error if both schedules are not of the same length
            let schedule_lower = vec![
                Some(21.0),
                None,
                None,
                Some(21.0),
                None,
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ];
            let schedule_upper = vec![Some(25.0), None, None, Some(25.0), None, Some(25.0)];
            let range_time_control = RangeTimeControl::new(
                schedule_lower,
                schedule_upper,
                simulation_time().step,
                0,
                1.,
                None,
            );
            assert!(range_time_control.is_err());

            // Test that it raises an error if a value in schedule_lower is not lower than or equal to the corresponding value in schedule_upper
            let schedule_lower = vec![
                Some(21.0),
                None,
                None,
                Some(21.0),
                None,
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ];
            let schedule_upper = vec![
                Some(25.0),
                None,
                None,
                Some(25.0),
                None,
                Some(25.0),
                Some(23.0),
                Some(15.0),
            ];
            let range_time_control = RangeTimeControl::new(
                schedule_lower,
                schedule_upper,
                simulation_time().step,
                0,
                1.,
                None,
            );
            assert!(range_time_control.is_err());

            // Test that it raises an error if a value in schedule_lower, and its corresponding value in schedule_upper are not of the same type
            let schedule_lower = vec![
                Some(21.0),
                None,
                None,
                Some(21.0),
                None,
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ];
            let schedule_upper = vec![
                Some(25.0),
                Some(12.0),
                None,
                Some(25.0),
                None,
                Some(25.0),
                Some(23.0),
                Some(15.0),
            ];
            let range_time_control = RangeTimeControl::new(
                schedule_lower,
                schedule_upper,
                simulation_time().step,
                0,
                1.,
                None,
            );
            assert!(range_time_control.is_err());
        }

        #[rstest]
        fn test_in_required_period() {
            // Test that RangeTimeControl objects return correct status for required period
            let results = [true, false, false, true, false, true, true, true];

            let range_time_control = create_range_time_control(
                simulation_time(),
                schedule_lower(),
                schedule_upper(),
                None,
            );

            for t_it in simulation_time_iterator() {
                assert_eq!(
                    range_time_control.in_required_period(t_it),
                    results[t_it.index]
                );
            }

            // NOTE the Python has some repeated assertions here which are not ported
        }

        #[rstest]
        fn test_is_on() {
            let range_time_control = create_range_time_control(
                simulation_time(),
                schedule_lower(),
                schedule_upper(),
                None,
            );

            for t_it in simulation_time_iterator() {
                assert_eq!(
                    range_time_control.is_on(t_it),
                    [true, false, false, true, false, true, true, true][t_it.index]
                );
            }
        }

        #[rstest]
        fn test_is_on_out_of_schedule() {
            let schedule_lower = [None, None, None, None, None, None, None, None];
            let schedule_upper = [25.0, 12.0, 12.0, 25.0, 12.0, 25.0, 23.0, 15.0];
            let range_time_control = create_range_time_control(
                simulation_time(),
                schedule_lower.to_vec(),
                schedule_upper.map(Some).to_vec(),
                None,
            );

            for t_it in simulation_time_iterator() {
                assert!(!range_time_control.is_on(t_it))
            }
        }

        #[rstest]
        fn test_is_on_from_previous_timestep() {
            let schedule_lower = [
                Some(21.0),
                None,
                None,
                Some(21.0),
                None,
                Some(21.0),
                Some(25.0),
                Some(15.0),
            ];
            let schedule_upper = [
                Some(25.0),
                Some(25.0),
                None,
                Some(25.0),
                None,
                Some(25.0),
                Some(27.0),
                Some(17.0),
            ];
            let range_time_control = create_range_time_control(
                simulation_time(),
                schedule_lower.to_vec(),
                schedule_upper.to_vec(),
                None,
            );

            let expected = [true, true, false, true, false, true, true, true];
            for t_it in simulation_time_iterator() {
                assert_eq!(range_time_control.is_on(t_it), expected[t_it.index])
            }
        }

        #[rstest]
        fn test_setpnt() {
            let schedule_lower = schedule_lower();
            let schedule_upper = schedule_upper();

            let (expected_lower, expected_upper) =
                match (schedule_lower.clone(), schedule_upper.clone()) {
                    (
                        ScheduleOrSetpointControl::Schedule(schedule_lower),
                        ScheduleOrSetpointControl::Schedule(schedule_upper),
                    ) => (schedule_lower, schedule_upper),
                    _ => unreachable!("Schedules should be of type ScheduleOrControl::Schedule"),
                };

            let range_time_control =
                create_range_time_control(simulation_time(), schedule_lower, schedule_upper, None);

            for (t_idx, t_it) in simulation_time_iterator().enumerate() {
                assert_eq!(
                    range_time_control.setpnt(t_it),
                    (expected_lower[t_idx], expected_upper[t_idx])
                );
            }
        }

        #[rstest]
        fn test_setpnt_lookahead() {
            // Test that setpnt returns the correct values when looking ahead in the warmup period
            let schedule_lower = [
                None,
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
                Some(20.0),
            ];
            let schedule_upper = [
                None,
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
                Some(22.0),
            ];

            let range_time_control = create_range_time_control(
                simulation_time(),
                schedule_lower.to_vec(),
                schedule_upper.to_vec(),
                Some(30.),
            );

            assert_eq!(
                range_time_control.setpnt(Timestep {
                    index: 0,
                    time: 0.0,
                    step: 1.0
                }),
                (Some(20.0), Some(22.0))
            );

            // Test it hits the end of the schedule if not finding any non None value
            let schedule_lower = [
                None, None, None, None, None, None, None, None, None, None, None, None, None, None,
                None, None, None, None, None, None, None, None, None, None,
            ];
            let schedule_upper = [
                None, None, None, None, None, None, None, None, None, None, None, None, None, None,
                None, None, None, None, None, None, None, None, None, None,
            ];
            let range_time_control = create_range_time_control(
                simulation_time(),
                schedule_lower.to_vec(),
                schedule_upper.to_vec(),
                Some(30.),
            );

            assert_eq!(
                range_time_control.setpnt(Timestep {
                    index: 0,
                    time: 0.0,
                    step: 1.0
                }),
                (None, None)
            );
        }

        // Python test test_setpnt_validity skipped as it uses patch
    }

    mod test_smart_appliance_control {
        use crate::core::controls::time_control::SmartApplianceControl;
        use crate::core::energy_supply::elec_battery::ElectricBattery;
        use crate::core::energy_supply::energy_supply::{EnergySupply, EnergySupplyBuilder};
        use crate::core::external_conditions::ExternalConditions;
        use crate::core::simulation_time::{SimulationTime, SimulationTimeIterator};
        use crate::input::{BatteryLocation, FuelType, SmartApplianceBattery};
        use approx::assert_relative_eq;
        use arcstr::ArcStr;
        use indexmap::{indexmap, IndexMap};
        use parking_lot::RwLock;
        use pretty_assertions::assert_eq;
        use rstest::*;
        use std::sync::Arc;

        #[fixture]
        fn simulation_time_iterator() -> SimulationTimeIterator {
            SimulationTime::new(0., 24., 1.).iter()
        }

        #[fixture]
        // create dummy external conditions
        fn external_conditions(
            simulation_time_iterator: SimulationTimeIterator,
        ) -> ExternalConditions {
            ExternalConditions::new(
                &simulation_time_iterator,
                vec![0.0; 24],
                vec![3.7; 24],
                vec![200.; 24].into_iter().map(|x| x.into()).collect(),
                vec![333.; 24],
                vec![0.; 24],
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
                None,
            )
            .unwrap()
        }

        #[fixture]
        fn energy_supply(
            simulation_time_iterator: SimulationTimeIterator,
            external_conditions: ExternalConditions,
        ) -> Arc<RwLock<EnergySupply>> {
            let electric_battery = ElectricBattery::new(
                100., // significant for test_add_appliance_demand, in Python Magic Mock is used instead
                1., // significant for test_add_appliance_demand, in Python Magic Mock is used instead
                0., // significant for test_add_appliance_demand, in Python Magic Mock is used instead
                0.001,
                1.5,
                -100., // significant for test_add_appliance_demand, in Python Magic Mock is used instead
                BatteryLocation::Inside, // significant for test_add_appliance_demand, in Python Magic Mock is used instead
                false,
                false,
                simulation_time_iterator.step_in_hours(),
                Arc::new(external_conditions),
            )
            .unwrap();

            Arc::new(RwLock::new(
                EnergySupply::new(
                    FuelType::Electricity,
                    simulation_time_iterator.total_steps(),
                    None,
                    indexmap! {"ElectricBattery".into() => electric_battery},
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                )
                .unwrap(),
            ))
        }

        #[fixture]
        fn smart_appliance_control(
            simulation_time_iterator: SimulationTimeIterator,
            energy_supply: Arc<RwLock<EnergySupply>>,
        ) -> SmartApplianceControl {
            let power_timeseries = &IndexMap::from([("mains elec".into(), vec![100.; 12])]);
            let non_appliance_demand_24hr =
                IndexMap::from([("mains elec".into(), vec![[0.1, 0.2]; 6].into_flattened())]);
            let battery_state_of_charge: IndexMap<ArcStr, Vec<f64>> =
                IndexMap::from([("mains elec".into(), vec![0.5; 12])]);
            let battery_24hr = SmartApplianceBattery {
                battery_state_of_charge,
                energy_into_battery_from_generation: IndexMap::new(),
                energy_into_battery_from_grid: IndexMap::new(),
                energy_out_of_battery: IndexMap::new(),
            };
            let energy_supplies = &IndexMap::from([("mains elec".into(), energy_supply)]);

            SmartApplianceControl::new(
                power_timeseries,
                2.,
                &simulation_time_iterator,
                non_appliance_demand_24hr,
                battery_24hr,
                energy_supplies,
                vec!["Clothes_drying".into()],
            )
            .unwrap()
        }

        #[rstest]
        fn test_init_invalid_length(
            simulation_time_iterator: SimulationTimeIterator,
            energy_supply: Arc<RwLock<EnergySupply>>,
        ) {
            let battery_state_of_charge: IndexMap<ArcStr, Vec<f64>> =
                IndexMap::from([(arcstr::literal!("mains elec"), vec![0.; 12])]);
            let battery_24hr = SmartApplianceBattery {
                battery_state_of_charge,
                energy_into_battery_from_generation: IndexMap::new(),
                energy_into_battery_from_grid: IndexMap::new(),
                energy_out_of_battery: IndexMap::new(),
            };
            let smart_appliance_control = SmartApplianceControl::new(
                &IndexMap::from([("mains elec".into(), vec![100.; 11])]),
                2.,
                &simulation_time_iterator,
                IndexMap::from([("mains elec".into(), vec![[0.1, 0.2]; 12].into_flattened())]),
                battery_24hr,
                &IndexMap::from([("mains elec".into(), energy_supply)]),
                vec!["Clothes_drying".into()],
            );

            assert!(smart_appliance_control.is_err());
        }

        #[rstest]
        fn test_ts_step(smart_appliance_control: SmartApplianceControl) {
            assert_eq!(smart_appliance_control.ts_step(0), 0);
            assert_eq!(smart_appliance_control.ts_step(23), 11);
            assert_eq!(smart_appliance_control.ts_step(24), 12);
        }

        #[rstest]
        fn test_add_appliance_demand(
            smart_appliance_control: SmartApplianceControl,
            mut simulation_time_iterator: SimulationTimeIterator,
        ) {
            let iteration = simulation_time_iterator.nth(5).unwrap();
            smart_appliance_control.add_appliance_demand(iteration.index, 100., "mains elec");
            assert_eq!(smart_appliance_control.get_demand(5, "mains elec"), -9950.2);
        }

        // test_add_appliance_demand_depletes_battery_by_terminal_energy and test_add_appliance_demand_no_usable_capacity disproportionately difficult to port as uses mocks

        #[rstest]
        fn test_update_demand_buffer(
            energy_supply: Arc<RwLock<EnergySupply>>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            // we create our own instance of SmartApplianceControl here
            // because we need different test data
            // NOTE in Python this is changed in an earlier test
            // but the state stays modified for this test

            let power_timeseries = &IndexMap::from([("mains elec".into(), vec![100.; 12])]);
            let non_appliance_demand_24hr =
                IndexMap::from([("mains elec".into(), vec![[0.1]; 12].into_flattened())]);
            let battery_state_of_charge: IndexMap<ArcStr, Vec<f64>> =
                IndexMap::from([("mains elec".into(), vec![0.0; 12])]);
            let battery_24hr = SmartApplianceBattery {
                battery_state_of_charge,
                energy_into_battery_from_generation: IndexMap::new(),
                energy_into_battery_from_grid: IndexMap::new(),
                energy_out_of_battery: IndexMap::new(),
            };
            let energy_supplies = &IndexMap::from([("mains elec".into(), energy_supply)]);

            let smart_appliance_control = SmartApplianceControl::new(
                power_timeseries,
                2.,
                &simulation_time_iterator,
                non_appliance_demand_24hr,
                battery_24hr,
                energy_supplies,
                vec!["Clothes_drying".into()],
            )
            .unwrap();

            for t_it in simulation_time_iterator {
                smart_appliance_control.update_demand_buffer(t_it).unwrap();
                assert_eq!(
                    smart_appliance_control.get_demand(t_it.index, "mains elec"),
                    0.1
                );
            }
        }

        #[rstest]
        fn test_get_demand(smart_appliance_control: SmartApplianceControl) {
            assert_relative_eq!(
                smart_appliance_control.get_demand(0, "mains elec"),
                -0.3,
                max_relative = 1e-8
            );
            assert_relative_eq!(
                smart_appliance_control.get_demand(1, "mains elec"),
                -0.2,
                max_relative = 1e-8
            );
        }

        #[rstest]
        fn test_get_demand_no_battery(simulation_time_iterator: SimulationTimeIterator) {
            let smart_appliance_control = SmartApplianceControl::new(
                &IndexMap::from([("mains elec".into(), vec![100.; 12])]),
                2.,
                &simulation_time_iterator.clone(),
                IndexMap::from([("mains elec".into(), vec![[0.1, 0.2]; 12].into_flattened())]),
                SmartApplianceBattery {
                    battery_state_of_charge: IndexMap::new(),
                    energy_into_battery_from_generation: IndexMap::new(),
                    energy_into_battery_from_grid: IndexMap::new(),
                    energy_out_of_battery: IndexMap::new(),
                },
                &IndexMap::from([(
                    "mains elec".into(),
                    Arc::new(RwLock::new(
                        EnergySupplyBuilder::new(
                            FuelType::Electricity,
                            simulation_time_iterator.total_steps(),
                        )
                        .build()
                        .unwrap(),
                    )),
                )]),
                vec!["Clothes_drying".into()],
            )
            .unwrap();

            assert_relative_eq!(smart_appliance_control.get_demand(0, "mains elec"), 0.2);
            assert_relative_eq!(smart_appliance_control.get_demand(1, "mains elec"), 0.3);
        }
    }

    mod test_charge_control {
        use super::*;
        use crate::core::external_conditions::ExternalConditions;
        use crate::core::units::Orientation360;
        use crate::corpus::external_air_temp_with_offset_fn;
        use pretty_assertions::assert_eq;

        fn simulation_time() -> SimulationTime {
            SimulationTime::new(0.0, 24.0, 1.0)
        }

        fn simulation_time_48_hours() -> SimulationTime {
            SimulationTime::new(0.0, 48.0, 1.0)
        }

        fn schedule() -> Vec<bool> {
            vec![
                true, true, true, true, true, true, true, true, false, false, false, false, false,
                false, false, false, true, true, true, true, false, false, false, false,
            ]
        }

        fn schedule_48_hours() -> Vec<bool> {
            [schedule(), vec![true; 24]].concat()
        }

        fn air_temperatures() -> Vec<f64> {
            vec![
                19.0, 0.0, 1.0, 2.0, 5.0, 7.0, 6.0, 12.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0,
                19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0,
            ]
        }

        fn wind_speeds() -> Vec<f64> {
            vec![
                3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1, 3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1,
                3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1,
            ]
        }

        fn wind_directions() -> Vec<Orientation360> {
            vec![
                300., 250., 220., 180., 150., 120., 100., 80., 60., 40., 20., 10., 50., 100., 140.,
                190., 200., 320., 330., 340., 350., 355., 315., 5.,
            ]
            .into_iter()
            .map(|x| x.into())
            .collect()
        }

        fn diffuse_horizontal_radiation() -> Vec<f64> {
            vec![
                0., 0., 0., 0., 35., 73., 139., 244., 320., 361., 369., 348., 318., 249., 225.,
                198., 121., 68., 19., 0., 0., 0., 0., 0.,
            ]
        }

        fn direct_beam_radiation() -> Vec<f64> {
            vec![
                0., 0., 0., 0., 0., 0., 7., 53., 63., 164., 339., 242., 315., 577., 385., 285.,
                332., 126., 7., 0., 0., 0., 0., 0.,
            ]
        }

        fn solar_reflectivity_of_ground() -> Vec<f64> {
            vec![
                0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
                0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
            ]
        }

        fn external_conditions() -> ExternalConditions {
            ExternalConditions::new(
                &simulation_time().iter(),
                air_temperatures(),
                wind_speeds(),
                wind_directions(),
                diffuse_horizontal_radiation(),
                direct_beam_radiation(),
                solar_reflectivity_of_ground(),
                51.383,
                -0.783,
                0,
                0,
                Some(0),
                1.,
                Some(1),
                Some(DaylightSavingsConfig::NotApplicable),
                false,
                false,
                // following starts/ends are corrected from Python tests which erroneously use previous
                // "start" field instead of "start360" (which has different origin for angle)
                serde_json::from_value(json!([
                    {"start360": 0, "end360": 45},
                    {"start360": 45, "end360": 90},
                    {"start360": 90, "end360": 135},
                    {"start360": 135, "end360": 180,
                        "shading": [
                            {"type": "obstacle", "height": 10.5, "distance": 12}
                        ]
                    },
                    {"start360": 180, "end360": 225},
                    {"start360": 225, "end360": 270},
                    {"start360": 270, "end360": 315},
                    {"start360": 315, "end360": 360}
                ]))
                .unwrap(),
                None,
            )
            .unwrap()
        }

        fn external_conditions_48_hours() -> ExternalConditions {
            ExternalConditions::new(
                &simulation_time_48_hours().iter(),
                [air_temperatures(), air_temperatures()].concat(),
                [wind_speeds(), wind_speeds()].concat(),
                [wind_directions(), wind_directions()].concat(),
                [
                    diffuse_horizontal_radiation(),
                    diffuse_horizontal_radiation(),
                ]
                .concat(),
                [direct_beam_radiation(), direct_beam_radiation()].concat(),
                [
                    solar_reflectivity_of_ground(),
                    solar_reflectivity_of_ground(),
                ]
                .concat(),
                51.383,
                -0.783,
                0,
                0,
                Some(0),
                1.,
                Some(1),
                Some(DaylightSavingsConfig::NotApplicable),
                false,
                false,
                // following starts/ends are corrected from Python tests which erroneously use previous
                // "start" field instead of "start360" (which has different origin for angle)
                serde_json::from_value(json!([
                    {"start360": 0, "end360": 45},
                    {"start360": 45, "end360": 90},
                    {"start360": 90, "end360": 135},
                    {"start360": 135, "end360": 180,
                        "shading": [
                            {"type": "obstacle", "height": 10.5, "distance": 12}
                        ]
                    },
                    {"start360": 180, "end360": 225},
                    {"start360": 225, "end360": 270},
                    {"start360": 270, "end360": 315},
                    {"start360": 315, "end360": 360}
                ]))
                .unwrap(),
                None,
            )
            .unwrap()
        }

        #[fixture]
        fn external_sensor() -> ExternalSensor {
            serde_json::from_value(json!({
                "correlation": [
                    {"temperature": 0.0, "max_charge": 1.0},
                    {"temperature": 10.0, "max_charge": 0.9},
                    {"temperature": 18.0, "max_charge": 0.0}
                ]
            }))
            .unwrap()
        }

        fn create_charge_control(
            logic_type: ControlLogicType,
            temp_charge_cut: Option<f64>,
            external_conditions: Option<ExternalConditions>,
            schedule: Vec<bool>,
        ) -> anyhow::Result<ChargeControl> {
            ChargeControl::new(
                logic_type,
                schedule,
                &simulation_time().iter(),
                0,
                1.,
                vec![Some(1.0), Some(0.8)],
                temp_charge_cut,
                None,
                external_conditions
                    .map(|ext_cond| external_air_temp_with_offset_fn(Arc::new(ext_cond))),
                Some(external_sensor()),
                None,
                Default::default(),
            )
        }

        fn create_charge_control_with_control(
            logic_type: ControlLogicType,
            temp_charge_cut: Option<f64>,
            external_conditions: Option<ExternalConditions>,
            control: OnOffControl,
        ) -> anyhow::Result<ChargeControl> {
            ChargeControl::new(
                logic_type,
                control,
                &simulation_time().iter(),
                0,
                1.,
                vec![Some(1.0), Some(0.8)],
                temp_charge_cut,
                None,
                external_conditions
                    .map(Arc::new)
                    .map(external_air_temp_with_offset_fn),
                Some(external_sensor()),
                None,
                Default::default(),
            )
        }

        #[fixture]
        // In the Pyhon set up code charge_control_1 and charge_control_2 are identical
        fn charge_control_1() -> ChargeControl {
            create_charge_control(
                ControlLogicType::Automatic,
                Some(15.5),
                Some(external_conditions()),
                schedule(),
            )
            .unwrap()
        }

        #[fixture]
        fn charge_control_3() -> ChargeControl {
            create_charge_control(
                ControlLogicType::Manual,
                None,
                Some(external_conditions()),
                schedule(),
            )
            .unwrap()
        }

        #[test]
        fn test_init() {
            let charge_control = create_charge_control(
                ControlLogicType::Manual,
                None,
                Some(external_conditions()),
                schedule(),
            )
            .unwrap();
            // in Python the checks are against energy_to_store, in Rust heat_retention_data combines data including energy_to_store
            assert!(charge_control.heat_retention_data.is_none());

            let charge_control = create_charge_control(
                ControlLogicType::HeatBattery,
                None,
                Some(external_conditions()),
                schedule(),
            )
            .unwrap();
            assert_eq!(
                charge_control
                    .heat_retention_data
                    .unwrap()
                    .energy_to_store
                    .read()
                    .as_ref()
                    .copied(),
                Some(0.)
            )
        }

        #[test]
        fn test_init_missing_parameters() {
            // When temp_charge_cut is None
            for logic_type in [
                ControlLogicType::Automatic,
                ControlLogicType::Celect,
                ControlLogicType::Hhrsh,
            ] {
                let charge_control = create_charge_control(
                    logic_type,
                    None,
                    Some(external_conditions()),
                    schedule(),
                );
                assert!(charge_control.is_err());
            }

            // When external_conditions is None
            for logic_type in [ControlLogicType::Hhrsh, ControlLogicType::HeatBattery] {
                let charge_control =
                    create_charge_control(logic_type, Some(15.5), None, schedule());
                assert!(charge_control.is_err());
            }
        }

        #[rstest]
        fn test_is_on(charge_control_1: ChargeControl) {
            for (t_idx, t_it) in simulation_time().iter().enumerate() {
                assert_eq!(
                    charge_control_1.is_on(t_it),
                    schedule()[t_idx],
                    "incorrect schedule returned"
                );
            }
        }

        #[rstest]
        fn test_is_on_separate_control() {
            let simulation_time = SimulationTime::new(0.0, 8.0, 1.0);
            let schedule = [false, true, true, true, false, true, true, true];
            let control = OnOffControl::OnOffTime(Arc::new(OnOffTimeControl::new(
                schedule.into_iter().map(Some).collect(),
                0,
                1.,
            )));
            let charge_control_1 = create_charge_control_with_control(
                ControlLogicType::Automatic,
                Some(15.5),
                Some(external_conditions()),
                control,
            )
            .unwrap();

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(charge_control_1.is_on(t_it), schedule[t_idx]);
            }
        }

        #[rstest]
        fn test_logic_type(charge_control_1: ChargeControl) {
            assert_eq!(charge_control_1.logic_type(), ControlLogicType::Automatic)
        }

        #[rstest]
        fn test_calculate_heating_degree_hours(charge_control_1: ChargeControl) {
            assert_eq!(
                charge_control_1
                    .calculate_heating_degree_hours(&VecDeque::from([Some(20.), Some(21.)]), 25.)
                    .unwrap(),
                9.
            );

            assert_eq!(
                charge_control_1
                    .calculate_heating_degree_hours(&VecDeque::from([Some(20.), Some(21.)]), 15.)
                    .unwrap(),
                0.
            );

            assert!(charge_control_1
                .calculate_heating_degree_hours(&VecDeque::from([Some(20.), Some(21.), None]), 15.)
                .is_none())
        }

        #[rstest]
        fn test_target_charge_automatic(charge_control_1: ChargeControl) {
            let simulation_time = simulation_time();
            let expected_target_charges = (
                vec![
                    0.0,
                    1.0,
                    0.99,
                    0.98,
                    0.95,
                    0.93,
                    0.9400000000000001,
                    0.675,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                    0.0,
                ],
                vec![
                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                ],
            );

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(12.5)),
                    expected_target_charges.0[t_idx],
                    "incorrect target charge returned"
                );
            }
            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(19.5)),
                    expected_target_charges.1[t_idx],
                    "incorrect target charge returned"
                );
            }
        }

        #[rstest]
        fn test_target_charge_manual(mut charge_control_1: ChargeControl) {
            let simulation_time = simulation_time();
            let expected_target_charges = vec![
                1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0,
            ];

            charge_control_1.logic_type = ControlLogicType::Manual;

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(12.5)),
                    expected_target_charges[t_idx],
                    "incorrect target charge returned"
                );
            }
        }

        #[rstest]
        fn test_target_charge_celect(mut charge_control_1: ChargeControl) {
            let simulation_time = simulation_time();
            let expected_target_charges = vec![
                0.0,
                1.0,
                0.99,
                0.98,
                0.95,
                0.93,
                0.9400000000000001,
                0.675,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
            ];

            charge_control_1.logic_type = ControlLogicType::Celect;

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(12.5)),
                    expected_target_charges[t_idx],
                    "incorrect target charge returned"
                );
            }
        }

        #[rstest]
        fn test_target_charge_automatic_no_sensor(mut charge_control_1: ChargeControl) {
            let simulation_time = simulation_time();
            let expected_target_charges = vec![
                1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0,
            ];

            charge_control_1.external_sensor = None;
            charge_control_1.logic_type = ControlLogicType::Automatic;

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(12.5)),
                    expected_target_charges[t_idx],
                    "incorrect target charge returned"
                );
            }
        }

        #[rstest]
        fn test_target_charge_celect_no_sensor(mut charge_control_1: ChargeControl) {
            let simulation_time = simulation_time();
            let expected_target_charges = vec![
                1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0,
            ];

            charge_control_1.external_sensor = None;
            charge_control_1.logic_type = ControlLogicType::Celect;

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(12.5)),
                    expected_target_charges[t_idx],
                    "incorrect target charge returned"
                );
            }
        }

        #[rstest]
        fn test_target_charge_hhrsh(mut charge_control_1: ChargeControl) {
            let simulation_time = simulation_time();
            let expected_target_charges = vec![
                1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0,
            ];

            charge_control_1.logic_type = ControlLogicType::Hhrsh;

            for (t_idx, t_it) in simulation_time.iter().enumerate() {
                assert_eq!(
                    charge_control_1.target_charge(t_it, Some(12.5)),
                    expected_target_charges[t_idx],
                    "incorrect target charge returned"
                );
            }
        }

        // (from Python) Check correction of nominal/json temp_charge_cut with monthly table.
        //               This function will most likely be superseded when the Electric Storage methodology
        //               is upgraded to consider more realistic manufacturers' controls and corresponding
        //               unit_test will be deprecated.
        #[rstest]
        fn test_temp_charge_cut_corr(
            charge_control_1: ChargeControl,
            charge_control_3: ChargeControl,
        ) {
            let timestep = simulation_time().iter().next().unwrap();
            assert_eq!(
                charge_control_1.temp_charge_cut_corr(timestep).unwrap(),
                15.5
            );
            assert!(charge_control_3.temp_charge_cut_corr(timestep).is_none())
        }

        #[rstest]
        fn test_temp_charge_cut_corr_temp_charge_cut_delta(mut charge_control_1: ChargeControl) {
            charge_control_1.temp_charge_cut_delta = Some(vec![
                0., 1., 2., 3., 4., 5., 6., 7., 8., 9., 10., 11., 12., 13., 14., 15., 16., 17.,
                18., 19., 20., 21., 22., 23.,
            ]);

            for t_it in simulation_time().iter() {
                assert_eq!(
                    charge_control_1.temp_charge_cut_corr(t_it).unwrap(),
                    15.5 + t_it.index as f64
                );
            }
        }

        #[rstest]
        fn test_temp_charge_cut_delta_length() {
            let charge_control = ChargeControl::new(
                ControlLogicType::Automatic,
                schedule(),
                &simulation_time().iter(),
                0,
                1.,
                vec![Some(1.0), Some(0.8)],
                Some(15.5),
                Some(vec![0., 0.]),
                Some(external_air_temp_with_offset_fn(Arc::new(
                    external_conditions(),
                ))),
                Some(external_sensor()),
                None,
                Default::default(),
            );

            assert!(charge_control.is_err());
        }

        #[test]
        fn test_energy_to_store() {
            let simulation_time = simulation_time_48_hours();

            // Using an ExternalConditions with a 48 simtime & fields with length of 48, because we
            // need air-temps to have a length of 48. Otherwise, a panic in `air_temp_with_offset`
            // occurs when trying to access `air_temps` by index. This doesn't happen in Python
            // because the 24 hour simtime from ExternalConditions is used to create the index,
            // rather than the simtime being passed through from ChargeControl. This might mean that
            // the Python test isn't set up correctly (reported upstream)
            let external_conditions = external_conditions_48_hours();

            let charge_control = ChargeControl::new(
                ControlLogicType::Hhrsh,
                schedule_48_hours(),
                &simulation_time.iter(),
                0,
                1.,
                vec![Some(1.0), Some(0.8)],
                Some(15.5),
                None,
                Some(external_air_temp_with_offset_fn(Arc::new(
                    external_conditions,
                ))),
                Some(external_sensor()),
                None,
                Default::default(),
            );

            let expected: Vec<Option<f64>> = [
                vec![None; 8],
                vec![Some(0.0); 8],
                vec![None; 4],
                vec![Some(0.0); 4],
                vec![Some(2400.0); 24],
            ]
            .concat();

            for (t_it, expected) in simulation_time.iter().zip(&expected) {
                let actual = charge_control
                    .as_ref()
                    .unwrap()
                    .energy_to_store(100., 70., t_it);
                assert_eq!(actual, *expected);
            }
        }

        #[test]
        fn test_energy_to_store_no_energy() {
            let simulation_time = simulation_time_48_hours();

            let mut external_conditions = external_conditions_48_hours();

            // because in the Python the external conditions (unlike in a non-test scenario) does not
            // have a reference to the same simulation time, we need to override the external_conditions here
            // to give it the same external temperature for all iterations as its first
            external_conditions.air_temps =
                vec![external_conditions.air_temps[0]; simulation_time.total_steps()];

            let mut charge_control = ChargeControl::new(
                ControlLogicType::Hhrsh,
                schedule_48_hours(),
                &simulation_time.iter(),
                0,
                1.,
                vec![Some(1.0), Some(0.8)],
                Some(15.5),
                None,
                Some(external_air_temp_with_offset_fn(Arc::new(
                    external_conditions,
                ))),
                Some(external_sensor()),
                None,
                Default::default(),
            )
            .unwrap();

            {
                let new_past_ext_temp = BoundedVecDeque::from_iter(repeat(Some(19.0)), 24);
                if let Some(mut past_ext_temp) = charge_control
                    .heat_retention_data
                    .as_mut()
                    .map(|data| data.past_ext_temp.write())
                {
                    *past_ext_temp = new_past_ext_temp;
                }
            }

            for t_it in simulation_time.iter() {
                let actual = charge_control.energy_to_store(100., 19., t_it);
                assert_eq!(actual, Some(0.));
            }
        }

        #[rstest]
        fn test_get_limit_factor_invalid(
            charge_control_1: ChargeControl,
            external_sensor: ExternalSensor,
        ) {
            charge_control_1.get_limit_factor(f64::NAN, &external_sensor.correlation);
            assert!(charge_control_1
                .obscure_error_reporter
                .found_error()
                .is_some());
        }

        // the below tests are from Test_ChargeControlSetPointAdapter in Python
        // skipping test_is_on_delegates_to_charge_control, test_in_required_period_delegates_to_is_on

        #[rstest]
        fn test_in_required_period_delegates_to_is_on() {
            let timestep = Timestep {
                index: 0,
                time: 0.,
                step: 1.,
            };

            let schedule = [true; 8];
            let charge_control = create_charge_control(
                ControlLogicType::HeatBattery,
                None,
                Some(external_conditions()),
                schedule.into(),
            )
            .unwrap();

            let actual = charge_control.in_required_period(timestep);
            assert_eq!(actual, true);

            let schedule = [false; 8];

            let charge_control = create_charge_control(
                ControlLogicType::HeatBattery,
                None,
                Some(external_conditions()),
                schedule.into(),
            )
            .unwrap();

            let actual = charge_control.in_required_period(timestep);
            assert_eq!(actual, false);
        }

        #[rstest]
        fn test_setpnt_returns_target_charge_when_on() {
            let timestep = Timestep {
                index: 0,
                time: 0.,
                step: 1.,
            };

            let schedule = [true; 8];
            let charge_control = create_charge_control(
                ControlLogicType::HeatBattery,
                None,
                Some(external_conditions()),
                schedule.into(),
            )
            .unwrap();

            let target_charge = charge_control.target_charge(timestep, None);
            let setpnt = charge_control.setpnt(timestep);

            assert_eq!(setpnt, Some(target_charge));

            let setpnt_required =
                ChargeControlSetPointAdapter::new(charge_control).setpnt_required(timestep);
            assert_eq!(setpnt_required, setpnt);
        }

        #[rstest]
        fn test_setpnt_returns_none_when_off() {
            let timestep = Timestep {
                index: 0,
                time: 0.,
                step: 1.,
            };

            let schedule = [false; 8];
            let charge_control = create_charge_control(
                ControlLogicType::HeatBattery,
                None,
                Some(external_conditions()),
                schedule.into(),
            )
            .unwrap();

            let setpnt = charge_control.setpnt(timestep);

            assert!(setpnt.is_none());
        }

        #[rstest]
        /// Test that the adapter integrates correctly with RangeTimeControl.
        ///
        /// Uses a HEAT_BATTERY ChargeControl with a known boolean schedule
        /// so expected setpoint values can be computed by hand.
        /// HEAT_BATTERY target_charge returns 1 when the schedule is on
        /// and 0 when off (binary), and the charge_level is set to 0.8
        /// for each day.  When on: target_charge_nominal = 0.8 (truthy)
        /// so target_charge = 1.  When off: target_charge_nominal = 0.0
        /// (falsy) so target_charge = 0.
        fn test_adapter_with_range_time_control() {
            let simtime = SimulationTime::new(0., 8., 1.);
            let schedule = [true, true, true, true, false, false, false, false];

            let charge_ctrl = ChargeControl::new(
                ControlLogicType::HeatBattery,
                schedule.to_vec(),
                &simtime.iter(),
                0,
                1.,
                vec![Some(0.8); 2],
                None,
                None,
                Some(Arc::new(|_, _| 16.0)),
                None,
                None,
                Default::default(),
            )
            .unwrap();

            let adapter = ChargeControlSetPointAdapter::new(charge_ctrl);

            // Use the adapter as the upper bound, with a fixed lower bound of 0.0
            let range_ctrl = RangeTimeControl::new(
                [0.0; 8].map(Some).to_vec(),
                ControlSetPoint::Charge(adapter),
                simtime.step,
                0,
                1.,
                None,
            )
            .unwrap();

            let expected_upper = [
                Some(1.0),
                Some(1.0),
                Some(1.0),
                Some(1.0),
                None,
                None,
                None,
                None,
            ];
            let expected_lower = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0].map(Some);

            for (t_idx, t_it) in simtime.iter().enumerate() {
                let (lower, upper) = range_ctrl.setpnt(t_it);
                assert_eq!(lower, expected_lower[t_idx]);
                assert_eq!(upper, expected_upper[t_idx]);
            }
        }
    }

    mod test_combination_time_control {
        use super::*;
        use crate::core::external_conditions::ExternalConditions;
        use crate::corpus::external_air_temp_with_offset_fn;
        use pretty_assertions::assert_eq;
        use std::collections::HashMap;

        #[fixture]
        fn simulation_time_1() -> SimulationTime {
            SimulationTime::new(0., 24., 1.)
        }

        #[fixture]
        fn schedule() -> Vec<bool> {
            vec![
                true, true, true, true, true, true, false, true, false, false, false, false, false,
                false, false, false, true, true, true, true, false, false, false, false,
            ]
        }

        #[fixture]
        fn external_conditions(simulation_time_1: SimulationTime) -> ExternalConditions {
            ExternalConditions::new(
                &simulation_time_1.iter(),
                vec![
                    19.0, 0.0, 1.0, 2.0, 5.0, 7.0, 6.0, 12.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0,
                    19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0,
                ],
                vec![
                    3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1, 3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1,
                    3.9, 3.8, 3.9, 4.1, 3.8, 4.2, 4.3, 4.1,
                ],
                vec![
                    300., 250., 220., 180., 150., 120., 100., 80., 60., 40., 20., 10., 50., 100.,
                    140., 190., 200., 320., 330., 340., 350., 355., 315., 5.,
                ]
                .into_iter()
                .map(Into::into)
                .collect(),
                vec![
                    0., 0., 0., 0., 35., 73., 139., 244., 320., 361., 369., 348., 318., 249., 225.,
                    198., 121., 68., 19., 0., 0., 0., 0., 0.,
                ],
                vec![
                    0., 0., 0., 0., 0., 0., 7., 53., 63., 164., 339., 242., 315., 577., 385., 285.,
                    332., 126., 7., 0., 0., 0., 0., 0.,
                ],
                vec![
                    0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
                    0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
                ],
                51.383,
                -0.783,
                0,
                0,
                Some(0),
                1.,
                Some(1),
                Some(DaylightSavingsConfig::NotApplicable),
                false,
                false,
                // following starts/ends are corrected from Python tests which erroneously use previous
                // "start" field instead of "start360" (which has different origin for angle)
                serde_json::from_value(json!([
                    {"start360": 0, "end360": 45},
                    {"start360": 45, "end360": 90},
                    {"start360": 90, "end360": 135},
                    {"start360": 135, "end360": 180,
                        "shading": [
                            {"type": "obstacle", "height": 10.5, "distance": 12}
                        ]
                    },
                    {"start360": 180, "end360": 225},
                    {"start360": 225, "end360": 270},
                    {"start360": 270, "end360": 315},
                    {"start360": 315, "end360": 360}
                ]))
                .unwrap(),
                None,
            )
            .unwrap()
        }

        #[fixture]
        fn external_sensor() -> ExternalSensor {
            serde_json::from_value(json!({
                "correlation": [
                    {"temperature": 0.0, "max_charge": 1.0},
                    {"temperature": 10.0, "max_charge": 0.9},
                    {"temperature": 18.0, "max_charge": 0.0}
                ]
            }))
            .unwrap()
        }

        #[fixture]
        fn charge_control(
            simulation_time_1: SimulationTime,
            schedule: Vec<bool>,
            external_conditions: ExternalConditions,
            external_sensor: ExternalSensor,
        ) -> ChargeControl {
            ChargeControl::new(
                ControlLogicType::Automatic,
                schedule,
                &simulation_time_1.iter(),
                0,
                1.,
                vec![Some(1.0), Some(0.8)],
                Some(15.5),
                None,
                Some(external_air_temp_with_offset_fn(Arc::new(
                    external_conditions,
                ))),
                Some(external_sensor),
                None,
                Default::default(),
            )
            .unwrap()
        }

        #[fixture]
        fn controls_1(charge_control: ChargeControl) -> IndexMap<ArcStr, Control> {
            IndexMap::from([
                (
                    "ctrl11".into(),
                    Control::OnOffTime(
                        OnOffTimeControl::new(
                            [true, false, false, true, true, true, true, true]
                                .into_iter()
                                .map(Some)
                                .collect_vec(),
                            0,
                            1.,
                        )
                        .into(),
                    ),
                ),
                ("ctrl12".into(), Control::Charge(charge_control.into())),
                (
                    "ctrl13".into(),
                    Control::OnOffTime(
                        OnOffTimeControl::new(
                            [true, true, false, false, true, false, true, true]
                                .into_iter()
                                .map(Some)
                                .collect_vec(),
                            0,
                            1.,
                        )
                        .into(),
                    ),
                ),
            ])
        }

        // test_invalid_controls from upstream is not expressible as RangeTimeControl cannot be passed to CombinationTimeControl (so test is not needed)

        #[rstest]
        fn test_evaluate_boolean_operation_is_on(
            combination_control_target_charge: CombinationTimeControl,
        ) {
            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::And,
                    &mut [false, false].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::And,
                    &mut [true, false].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::And,
                    &mut [false, true].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::And,
                    &mut [true, true].iter().copied(),
                ),
                true
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Or,
                    &mut [false, false].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Or,
                    &mut [false, true].iter().copied(),
                ),
                true
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Or,
                    &mut [true, false].iter().copied(),
                ),
                true
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Or,
                    &mut [true, true].iter().copied(),
                ),
                true
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Xor,
                    &mut [false, false].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Xor,
                    &mut [false, true].iter().copied(),
                ),
                true
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Xor,
                    &mut [true, false].iter().copied(),
                ),
                true
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Xor,
                    &mut [true, true].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Not,
                    &mut [true].iter().copied(),
                ),
                false
            );

            assert_eq!(
                combination_control_target_charge.evaluate_boolean_operation_is_on(
                    ControlCombinationOperation::Not,
                    &mut [false].iter().copied(),
                ),
                true
            );
        }

        // TODO: proper error handling, e.g. evaluate_boolean_operation_is_on should return Result
        #[should_panic]
        #[rstest]
        fn test_evaluate_boolean_operation_is_on_invalid_1(
            combination_control_target_charge: CombinationTimeControl,
        ) {
            combination_control_target_charge.evaluate_boolean_operation_is_on(
                ControlCombinationOperation::Not,
                &mut [true, true].iter().copied(),
            );
        }

        #[should_panic]
        #[rstest]
        fn test_evaluate_boolean_operation_is_on_invalid_2(
            combination_control_target_charge: CombinationTimeControl,
        ) {
            combination_control_target_charge.evaluate_boolean_operation_is_on(
                ControlCombinationOperation::Max,
                &mut [true].iter().copied(),
            );
        }

        #[should_panic]
        #[rstest]
        fn test_evaluate_boolean_operation_is_on_invalid_3(
            combination_control_target_charge: CombinationTimeControl,
        ) {
            combination_control_target_charge.evaluate_boolean_operation_is_on(
                ControlCombinationOperation::Min,
                &mut [true].iter().copied(),
            );
        }

        // skipped the following tests as Rust compiler makes it impossible to pass in an invalid
        // control type:
        // test_evaluate_control_in_req_period_invalid
        // test_evaluate_control_setpnt

        // skipped: test_evaluate_combination_target_charge & test_evaluate_combination_target_charge_more_charge_control
        // as method under test (evaluate_combination_target_charge) not actually used by any
        // implementation code

        #[rstest]
        fn test_evaluate_combination_in_req_period(
            combination_control_req: CombinationTimeControl,
            simulation_time: SimulationTimeIterator,
        ) {
            let simtime: SimulationTime = (&simulation_time).into();

            let mut control = combination_control_req.clone();

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "AND", "controls": ["ctrl4", "ctrl9"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_in_req_period("main", t_it)
                        .unwrap(),
                    [true, false, true, true, true, false, true, true][t_idx]
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "OR", "controls": ["ctrl4", "ctrl9"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_in_req_period("main", t_it)
                        .unwrap(),
                    [true, true, true, true, true, true, true, true][t_idx]
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "XOR", "controls": ["ctrl4", "ctrl9"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_in_req_period("main", t_it)
                        .unwrap(),
                    [false, true, false, false, false, true, false, false][t_idx]
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "MAX", "controls": ["ctrl4", "ctrl9"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_in_req_period("main", t_it)
                        .unwrap(),
                    [true, true, true, true, true, true, true, true][t_idx]
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "MIN", "controls": ["ctrl4", "ctrl9"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_in_req_period("main", t_it)
                        .unwrap(),
                    [true, true, true, true, true, true, true, true][t_idx]
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "MEAN", "controls": ["ctrl4", "ctrl9"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_in_req_period("main", t_it)
                        .unwrap(),
                    [true, true, true, true, true, true, true, true][t_idx]
                );
            }

            control.set_combinations(
                serde_json::from_value(json!({"main": {"operation": "AND", "controls": []}}))
                    .unwrap(),
            );

            assert!(control
                .evaluate_combination_in_req_period("main", simtime.iter().current_iteration())
                .is_err());
        }

        #[rstest]
        fn test_evaluate_combination_in_req_period_invalid(
            combination_control_req: CombinationTimeControl,
            simulation_time: SimulationTimeIterator,
        ) {
            let simtime: SimulationTime = (&simulation_time).into();

            let mut control = combination_control_req.clone();

            // OnOff + Setpoint combination in_req_perdioc() only supports the AND operation

            control.set_combinations(
                serde_json::from_value(json!({
                    "main": {"operation": "OR", "controls": ["ctrl9", "comb1"]},
                    "comb1": {"operation": "OR", "controls": ["ctrl4", "ctrl1"]},
                }))
                .unwrap(),
            );

            assert!(control
                .evaluate_combination_in_req_period("main", simtime.iter().current_iteration())
                .is_err());

            // OnOff + OnOff combination is not applicable for in_req_period() operation

            control.set_combinations(
                serde_json::from_value(json!({
                    "main": {"operation": "OR", "controls": ["ctrl2", "ctrl1"]},
                }))
                .unwrap(),
            );

            assert!(control
                .evaluate_combination_in_req_period("main", simtime.iter().current_iteration())
                .is_err());

            control.set_combinations(
                serde_json::from_value(json!({
                    "main": {"operation": "AND", "controls": []},
                }))
                .unwrap(),
            );

            assert!(control
                .evaluate_combination_in_req_period("main", simtime.iter().current_iteration())
                .is_err());
        }

        #[rstest]
        fn test_evaluate_combination_setpnt(
            combination_control_req: CombinationTimeControl,
            simulation_time: SimulationTimeIterator,
        ) {
            let simtime: SimulationTime = (&simulation_time).into();

            let mut control = combination_control_req.clone();

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "MIN", "controls": ["ctrl4", "ctrl5"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_setpnt("main", None, t_it)
                        .unwrap(),
                    [45.0, 47.0, 50.0, 48.0, 48.0, 48.0, 48.0, 48.0][t_idx].into()
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "MAX", "controls": ["ctrl4", "ctrl5"]}}),
                )
                .unwrap(),
            );

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_setpnt("main", None, t_it)
                        .unwrap(),
                    [52.0, 52.0, 52.0, 52.0, 52.0, 52.0, 52.0, 52.0][t_idx].into()
                );
            }

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "MEAN", "controls": ["ctrl4", "ctrl5"]}}),
                )
                .unwrap(),
            );

            // (from Python)
            //# Arithmetic mean of ctrl4 and ctrl5 per timestep:
            // ctrl4 = [45, 47, 50, 48, 48, 48, 48, 48], ctrl5 = 52 throughout.
            // (45+52)/2=48.5, (47+52)/2=49.5, (50+52)/2=51.0, (48+52)/2=50.0
            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    control
                        .evaluate_combination_setpnt("main", None, t_it)
                        .unwrap(),
                    [48.5, 49.5, 51.0, 50.0, 50.0, 50.0, 50.0, 50.0][t_idx].into()
                );
            }

            control.set_combinations(
                serde_json::from_value(json!({"main": {"operation": "AND", "controls": []}}))
                    .unwrap(),
            );

            assert!(control
                .evaluate_combination_setpnt("main", None, simtime.iter().current_iteration())
                .is_err());
        }

        #[rstest]
        fn test_evaluate_combination_setpnt_invalid(
            combination_control_req: CombinationTimeControl,
            simulation_time: SimulationTimeIterator,
        ) {
            let simtime: SimulationTime = (&simulation_time).into();

            let mut control = combination_control_req.clone();

            // Exactly one setpoint required in AND operation involving setpoint control

            // (cannot port this setup and assertion because the OnOffTimeControl objects
            // in the Python are given a float, which is contra the typing in Python and
            // inexpressible in Rust)

            // OnOff + Setpoint combination setpnt() only supports the AND operation

            // NB. the Python here, incorrectly, uses OnOffTimeControls for both control objects
            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "OR", "controls": ["ctrl1", "ctrl2"]}}),
                )
                .unwrap(),
            );
            control.set_controls(IndexMap::from([
                (
                    "ctrl1".into(),
                    TimeControl::Setpoint(
                        SetpointTimeControl::new(vec![Some(20.); 8], 0, 1., None, None, 1., None)
                            .into(),
                    ),
                ),
                (
                    "ctr12".into(),
                    TimeControl::OnOff(OnOffTimeControl::new(vec![Some(true)], 0, 1.).into()),
                ),
            ]));

            assert!(control
                .evaluate_combination_setpnt("main", None, simtime.iter().current_iteration())
                .is_err());

            // Unsupported operation: SupportedOperation.AND

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "AND", "controls": ["ctrl1", "ctrl2"]}}),
                )
                .unwrap(),
            );
            control.set_controls(IndexMap::from([
                (
                    "ctrl1".into(),
                    TimeControl::Setpoint(
                        SetpointTimeControl::new(
                            vec![45.0, 47.0, 50.0, 48.0, 48.0, 48.0, 48.0, 48.0]
                                .into_iter()
                                .map(Into::into)
                                .collect(),
                            0,
                            1.,
                            None,
                            None,
                            1.,
                            None,
                        )
                        .into(),
                    ),
                ),
                (
                    "ctr12".into(),
                    TimeControl::Setpoint(
                        SetpointTimeControl::new(
                            vec![45.0, 47.0, 50.0, 48.0, 48.0, 48.0, 48.0, 48.0]
                                .into_iter()
                                .map(Into::into)
                                .collect(),
                            0,
                            1.,
                            None,
                            None,
                            1.,
                            None,
                        )
                        .into(),
                    ),
                ),
            ]));

            assert!(control
                .evaluate_combination_setpnt("main", None, simtime.iter().current_iteration())
                .is_err());

            // OnOff + OnOff combination is not applicable for setpnt() operation

            control.set_combinations(
                serde_json::from_value(
                    json!({"main": {"operation": "OR", "controls": ["ctrl1", "ctrl2"]}}),
                )
                .unwrap(),
            );
            control.set_controls(IndexMap::from([
                (
                    "ctrl1".into(),
                    TimeControl::OnOff(
                        OnOffTimeControl::new(
                            vec![false, false, false, true, true, true, true, true]
                                .into_iter()
                                .map(Into::into)
                                .collect(),
                            0,
                            1.,
                        )
                        .into(),
                    ),
                ),
                (
                    "ctrl2".into(),
                    TimeControl::OnOff(
                        OnOffTimeControl::new(
                            vec![false, true, false, false, true, false, true, true]
                                .into_iter()
                                .map(Into::into)
                                .collect(),
                            0,
                            1.,
                        )
                        .into(),
                    ),
                ),
            ]));

            assert!(control
                .evaluate_combination_setpnt("main", None, simtime.iter().current_iteration())
                .is_err());
        }

        #[rstest]
        fn test_is_on(
            combination_control_on_off: CombinationTimeControl,
            simulation_time_for_combinations: SimulationTime,
        ) {
            for (t_idx, t_it) in simulation_time_for_combinations.iter().enumerate() {
                assert_eq!(
                    combination_control_on_off.is_on(t_it),
                    [false, false, false, false, false, false, true, false][t_idx]
                );
            }
        }

        #[rstest]
        fn test_setpnt(
            combination_control_setpoint: CombinationTimeControl,
            simulation_time_for_combinations: SimulationTime,
        ) {
            for (t_idx, t_it) in simulation_time_for_combinations.iter().enumerate() {
                assert_eq!(
                    combination_control_setpoint.setpnt(t_it),
                    [None, Some(52.0), None, None, None, None, Some(52.0), None][t_idx]
                );
                // None of the setpoint controls held has an advanced start, so the required
                // setpoint is the same
                assert_eq!(
                    combination_control_setpoint.setpnt_required(t_it),
                    [None, Some(52.0), None, None, None, None, Some(52.0), None][t_idx]
                );
            }
        }

        #[rstest]
        /// Test that the required setpoint of a combination excludes advanced start
        ///
        /// A setpoint control anticipating a rise from 18 to 21 degC at the third timestep, with
        /// one timestep of advanced start, is combined by MAX with one fixed at 19 degC. The
        /// combination aims at the raised setpoint a timestep early, but requires only 19 degC
        /// until the rise is due.
        fn test_setpnt_required_excludes_advanced_start_of_controls_held() {
            let simtime = SimulationTime::new(0., 4., 1.);

            let controls: HashMap<&'static str, SetpointTimeControl> = [
                (
                    "rising",
                    SetpointTimeControl::new(
                        [18.0, 18.0, 21.0, 21.0].map(Some).to_vec(),
                        0,
                        1.,
                        None,
                        Some(1.),
                        simtime.step,
                        SetpointChangeDirection::Rising.into(),
                    ),
                ),
                (
                    "fixed",
                    SetpointTimeControl::new(
                        [19.0, 19.0, 19.0, 19.0].map(Some).to_vec(),
                        0,
                        1.,
                        None,
                        None,
                        simtime.step,
                        None,
                    ),
                ),
            ]
            .into();

            let combination = CombinationTimeControl::new(
                serde_json::from_value(
                    json!({"main": {"operation": "MAX", "controls": ["rising", "fixed"]}}),
                )
                .unwrap(),
                controls
                    .into_iter()
                    .map(|(k, v)| (k.into(), TimeControl::Setpoint(Arc::new(v))))
                    .collect(),
            )
            .unwrap();

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    combination.setpnt(t_it),
                    [19.0, 21.0, 21.0, 21.0].map(Some)[t_idx]
                );
                assert_eq!(
                    combination.setpnt_required(t_it),
                    [19.0, 19.0, 21.0, 21.0].map(Some)[t_idx]
                );
            }
        }

        #[rstest]
        /// Test the setpoint required where a member requires none
        ///
        /// A control at 21 degC is off for the middle two timesteps, with two timesteps of
        /// advanced start, so it aims at 21 degC throughout but requires nothing while off. With
        /// every member off, or the setpoint member of an AND off, nothing is required. Under MAX,
        /// MIN and MEAN alongside a fixed 18 degC control, which requires a setpoint throughout,
        /// the combination is refused while the first is off, as it is with a member held at a
        /// 16 degC minimum while off, or one with no setpoint at all.
        fn test_members_requiring_setpoints_at_different_times() {
            fn controls_for(simtime: SimulationTime) -> IndexMap<ArcStr, TimeControl> {
                fn control_with_gap(simtime: SimulationTime) -> SetpointTimeControl {
                    SetpointTimeControl::new(
                        vec![Some(21.0), None, None, Some(21.0)],
                        0,
                        1.,
                        None,
                        Some(2.),
                        simtime.step,
                        None,
                    )
                }

                [
                    ("gap", TimeControl::from(control_with_gap(simtime))),
                    ("gap_other", control_with_gap(simtime).into()),
                    (
                        "gap_no_advanced_start",
                        SetpointTimeControl::new(
                            vec![Some(21.0), None, None, Some(21.0)],
                            0,
                            1.,
                            None,
                            None,
                            simtime.step,
                            None,
                        )
                        .into(),
                    ),
                    (
                        "gap_setback",
                        SetpointTimeControl::new(
                            vec![Some(21.0), None, None, Some(21.0)],
                            0,
                            1.,
                            SetpointBoundsInput::MinOnly { setpoint_min: 16.0 }.into(),
                            None,
                            simtime.step,
                            None,
                        )
                        .into(),
                    ),
                    (
                        "fixed",
                        SetpointTimeControl::new(
                            vec![Some(18.0); 4],
                            0,
                            1.,
                            None,
                            None,
                            simtime.step,
                            None,
                        )
                        .into(),
                    ),
                    (
                        "on",
                        OnOffTimeControl::new([true; 4].map(Some).to_vec(), 0, 1.).into(),
                    ),
                ]
                .into_iter()
                .map(|(k, v)| (k.into(), v))
                .collect()
            }

            // Expected (setpnt, setpnt_required, in_required_period) per timestep
            let in_gap = [true, false, false, true];

            type Cases = IndexMap<
                (&'static str, [&'static str; 2]),
                ([Option<f64>; 4], [Option<f64>; 4], [bool; 4]),
            >;

            let cases: Cases = [
                (
                    ("MAX", ["gap", "gap_other"]),
                    (
                        [21.0; 4].map(Some),
                        [Some(21.0), None, None, Some(21.0)],
                        in_gap,
                    ),
                ),
                (
                    ("AND", ["gap", "on"]),
                    (
                        [21.0; 4].map(Some),
                        [Some(21.0), None, None, Some(21.0)],
                        in_gap,
                    ),
                ),
                (
                    ("AND", ["gap_no_advanced_start", "on"]),
                    (
                        [Some(21.0), None, None, Some(21.0)],
                        [Some(21.0), None, None, Some(21.0)],
                        in_gap,
                    ),
                ),
            ]
            .into();

            for ((operation, members), expected) in cases {
                let (expected_setpnt, expected_required, expected_in_required_period) = expected;
                let simtime = SimulationTime::new(0., 4., 1.);
                let combination = CombinationTimeControl::new(
                    serde_json::from_value(
                        json!({"main": {"operation": operation, "controls": members}}),
                    )
                    .unwrap(),
                    controls_for(simtime),
                )
                .unwrap();

                for (t_idx, t_it) in simtime.iter().enumerate() {
                    assert_eq!(combination.setpnt(t_it), expected_setpnt[t_idx]);
                    assert_eq!(combination.setpnt_required(t_it), expected_required[t_idx]);
                    assert_eq!(
                        combination.in_required_period(t_it),
                        expected_in_required_period[t_idx].into()
                    );
                }
            }

            // Refused while the first member is off; the setpoint aimed at is refused too where
            // that member has none
            let cases_refused: IndexMap<(&'static str, [&'static str; 2]), [Option<f64>; 4]> = [
                (("MAX", ["gap", "fixed"]), [21.0; 4].map(Some)),
                (("MIN", ["gap", "fixed"]), [18.0; 4].map(Some)),
                (("MEAN", ["gap", "fixed"]), [19.5; 4].map(Some)), // MEAN of 21 and 18
                (
                    ("MIN", ["gap_setback", "fixed"]),
                    [18.0, 16.0, 16.0, 18.0].map(Some),
                ),
                (
                    ("MAX", ["gap_no_advanced_start", "fixed"]),
                    [Some(21.0), None, None, Some(21.0)],
                ),
            ]
            .into();

            for ((operation, members), expected_setpnt) in cases_refused {
                let simtime = SimulationTime::new(0., 4., 1.);
                let combination = CombinationTimeControl::new(
                    serde_json::from_value(
                        json!({"main": {"operation": operation, "controls": members}}),
                    )
                    .unwrap(),
                    controls_for(simtime),
                )
                .unwrap();

                for (t_idx, t_it) in simtime.iter().enumerate() {
                    // we don't expect lack of a value to raise and are already modelling optionality with the Option enum
                    assert_eq!(combination.setpnt(t_it), expected_setpnt[t_idx]);
                    if [1, 2].contains(&t_idx) {
                        assert!(combination.setpnt_required(t_it).is_none());
                    } else {
                        assert_eq!(combination.setpnt_required(t_it), expected_setpnt[t_idx]);
                    }
                }
            }
        }

        #[rstest]
        /// Test that OR and XOR of setpoints are unsupported whether or not a member has a setpoint
        ///
        /// The rules for a member requiring no setpoint apply only to MAX, MIN and MEAN, so OR
        /// and XOR of a fixed 21 degC control and one never scheduled raise the same error as with
        /// every member set, for the setpoint aimed at and the one required alike.
        fn test_member_without_setpoint_in_unsupported_operation() {
            for operation in ["OR", "XOR"] {
                let simtime = SimulationTime::new(0., 1., 1.);
                let combination = CombinationTimeControl::new(
                    serde_json::from_value(
                        json!({"main": {"operation": operation, "controls": ["never", "fixed"]}}),
                    )
                    .unwrap(),
                    [
                        (
                            "never",
                            SetpointTimeControl::new(
                                vec![None],
                                0,
                                1.,
                                None,
                                None,
                                simtime.step,
                                None,
                            ),
                        ),
                        (
                            "fixed",
                            SetpointTimeControl::new(
                                vec![Some(21.0)],
                                0,
                                1.,
                                None,
                                None,
                                simtime.step,
                                None,
                            ),
                        ),
                    ]
                    .into_iter()
                    .map(|(k, v)| (k.into(), v.into()))
                    .collect(),
                )
                .unwrap();

                let timestep = simtime.iter().next().unwrap();

                assert!(combination.setpnt(timestep).is_none()); // resolving this as None because ideally an invalid combination should be detected on instantiation of the combination control
                assert!(combination.setpnt_required(timestep).is_none()); // resolving this as None because ideally an invalid combination should be detected on instantiation of the combination control
            }
        }

        #[rstest]
        fn test_in_required_period(
            combination_control_req: CombinationTimeControl,
            simulation_time_for_combinations: SimulationTime,
        ) {
            for (t_idx, t_it) in simulation_time_for_combinations.iter().enumerate() {
                assert_eq!(
                    combination_control_req.in_required_period(t_it),
                    Some([true, false, false, true, true, false, true, true][t_idx]),
                    "incorrect required period returned on iteration {}",
                    t_idx + 1
                );
            }
        }

        #[rstest]
        fn test_is_on_cost(
            combination_control_on_off_cost: CombinationTimeControl,
            simulation_time_for_combinations: SimulationTime,
        ) {
            for (t_idx, t_it) in simulation_time_for_combinations.iter().enumerate() {
                assert_eq!(
                    combination_control_on_off_cost.is_on(t_it),
                    [false, true, false, false, false, false, true, false][t_idx]
                );
            }
        }

        #[rstest]
        fn test_target_charge(
            combination_control_target_charge: CombinationTimeControl,
            combination_control_target_charge1: CombinationTimeControl,
            simulation_time: SimulationTimeIterator,
        ) {
            let simtime: SimulationTime = (&simulation_time).into();

            for (t_idx, t_it) in simtime.iter().enumerate() {
                assert_eq!(
                    combination_control_target_charge
                        .target_charge(t_it, None)
                        .unwrap(),
                    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,][t_idx]
                );
            }

            assert!(combination_control_target_charge1
                .target_charge(simtime.iter().current_iteration(), None)
                .is_err());
        }

        #[rstest]
        fn test_max_min_mean_operations_logic() {
            let simtime_short = SimulationTime::new(0., 4., 1.);

            let controls: IndexMap<ArcStr, TimeControl> = IndexMap::from([
                (
                    "ctrl_a".into(),
                    TimeControl::OnOff(
                        OnOffTimeControl::new(
                            vec![false, false, true, true]
                                .into_iter()
                                .map(Into::into)
                                .collect(),
                            0,
                            1.,
                        )
                        .into(),
                    ),
                ),
                (
                    "ctrl_b".into(),
                    TimeControl::OnOff(
                        OnOffTimeControl::new(
                            vec![false, false, false, true]
                                .into_iter()
                                .map(Into::into)
                                .collect(),
                            0,
                            1.,
                        )
                        .into(),
                    ),
                ),
                (
                    "ctrl_c".into(),
                    TimeControl::Setpoint(
                        SetpointTimeControl::new(
                            vec![None, Some(20.0), None, None],
                            0,
                            1.,
                            None,
                            None,
                            1.,
                            None,
                        )
                        .into(),
                    ),
                ),
            ]);

            for operation in ["MAX", "MIN", "MEAN"] {
                let combination: ControlCombinations = serde_json::from_value(json!({
                    "main": {"operation": operation, "controls": ["ctrl_a", "ctrl_b", "ctrl_c"]}
                }))
                .unwrap();

                let combination_control =
                    CombinationTimeControl::new(combination, controls.clone()).unwrap();

                let expected_results = [false, true, true, true];

                for (t_idx, t_it) in simtime_short.iter().enumerate() {
                    let result = combination_control.is_on(t_it);
                    assert_eq!(result, expected_results[t_idx]);
                }
            }
        }
    }

    #[fixture]
    fn simulation_time_for_charge_control() -> SimulationTime {
        SimulationTime::new(0.0, 24.0, 1.0)
    }

    #[fixture]
    fn schedule_for_charge_control() -> Vec<bool> {
        vec![
            true, true, true, true, true, true, true, true, false, false, false, false, false,
            false, false, false, true, true, true, true, false, false, false, false,
        ]
    }

    #[fixture]
    fn charge_control_for_combination(
        simulation_time_for_charge_control: SimulationTime,
        schedule_for_charge_control: Vec<bool>,
    ) -> ChargeControl {
        // in the upstream Python tests, a simulation time in injected into the external conditions object
        // used in tests for the combination control that is different than the one iterated on in the test,
        // which means that it is never iterated and reported external conditions are always as per the first
        // timestep. therefore the following is a changed external conditions object that repeats the first value
        // for e.g. air temps, in order to replicate the unrealistic behaviour in the Python.
        let external_conditions = ExternalConditions::new(
            &simulation_time_for_charge_control.iter(),
            vec![
                19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0,
                19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0, 19.0,
            ],
            vec![
                3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9,
                3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9, 3.9,
            ],
            vec![
                300., 300., 300., 300., 300., 300., 300., 300., 300., 300., 300., 300., 300., 300.,
                300., 300., 300., 300., 300., 300., 300., 300., 300., 300.,
            ]
            .into_iter()
            .map(Into::into)
            .collect(),
            vec![
                0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.,
                0., 0., 0.,
            ],
            vec![
                0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.,
                0., 0., 0.,
            ],
            vec![
                0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
                0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2,
            ],
            51.383,
            -0.783,
            0,
            0,
            Some(0),
            1.,
            Some(1),
            Some(DaylightSavingsConfig::NotApplicable),
            false,
            false,
            // following starts/ends are corrected from Python tests which erroneously use previous
            // "start" field instead of "start360" (which has different origin for angle)
            serde_json::from_value(json!([
                {"start360": 0, "end360": 45},
                {"start360": 45, "end360": 90},
                {"start360": 90, "end360": 135},
                {"start360": 135, "end360": 180,
                    "shading": [
                        {"type": "obstacle", "height": 10.5, "distance": 12}
                    ]
                },
                {"start360": 180, "end360": 225},
                {"start360": 225, "end360": 270},
                {"start360": 270, "end360": 315},
                {"start360": 315, "end360": 360}
            ]))
            .unwrap(),
            None,
        )
        .unwrap();
        let external_sensor: ExternalSensor = serde_json::from_value(json!({
            "correlation": [
                {"temperature": 0.0, "max_charge": 1.0},
                {"temperature": 10.0, "max_charge": 0.9},
                {"temperature": 18.0, "max_charge": 0.0}
            ]
        }))
        .unwrap();

        ChargeControl::new(
            ControlLogicType::Automatic,
            schedule_for_charge_control,
            &simulation_time_for_charge_control.iter(),
            0,
            1.,
            [1.0, 0.8].into_iter().map(Some).collect(),
            Some(15.5),
            None,
            Some(external_air_temp_with_offset_fn(Arc::new(
                external_conditions,
            ))),
            Some(external_sensor),
            None,
            Default::default(),
        )
        .unwrap()
    }

    #[fixture]
    fn controls_for_combination(
        simulation_time_for_charge_control: SimulationTime,
    ) -> IndexMap<ArcStr, TimeControl> {
        let cost_schedule = vec![
            5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0, 10.0, 10.0, 10.0, 10.0,
            10.0, 10.0, 5.0, 5.0, 5.0, 5.0, 5.0, 5.0,
        ];
        let cost_minimising_control = TimeControl::OnOffCostMinimising(
            OnOffCostMinimisingTimeControl::new(
                cost_schedule,
                &simulation_time_for_charge_control.iter(),
                0,
                1.,
                5.0, // Need 12 "on" hours
            )
            .unwrap()
            .into(),
        );

        IndexMap::from([
            (
                "ctrl1".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, true, false, true, true, true, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl2".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [false, true, true, false, false, false, true, false]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl3".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, false, true, false, false, false, true, false]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl4".into(),
                TimeControl::Setpoint(
                    SetpointTimeControl::new(
                        [45.0, 47.0, 50.0, 48.0, 48.0, 48.0, 48.0, 48.0]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                        Default::default(),
                        Default::default(),
                        1.,
                        None,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl5".into(),
                TimeControl::Setpoint(
                    SetpointTimeControl::new(
                        [52.0, 52.0, 52.0, 52.0, 52.0, 52.0, 52.0, 52.0]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                        Default::default(),
                        Default::default(),
                        1.,
                        None,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl6".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, true, false, true, true, true, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl7".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [false, true, false, false, false, false, true, false]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl8".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, false, false, true, true, true, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl9".into(),
                TimeControl::Setpoint(
                    SetpointTimeControl::new(
                        vec![
                            Some(45.0),
                            None,
                            Some(50.0),
                            Some(48.0),
                            Some(48.0),
                            None,
                            Some(48.0),
                            Some(48.0),
                        ],
                        0,
                        1.,
                        Default::default(),
                        Default::default(),
                        1.,
                        None,
                    )
                    .into(),
                ),
            ),
            ("ctrl10".into(), cost_minimising_control),
        ])
    }

    #[fixture]
    fn combination_control_on_off(
        controls_for_combination: IndexMap<ArcStr, TimeControl>,
    ) -> CombinationTimeControl {
        let combination_on_off: ControlCombinations = serde_json::from_value(json!({
            "main": {"operation": "AND", "controls": ["ctrl1", "ctrl2", "comb1", "comb2"]},
            "comb1": {"operation": "OR", "controls": ["ctrl3", "comb3"]},
            "comb2": {"operation": "MAX", "controls": ["ctrl4", "ctrl5"]},
            "comb3": {"operation": "XOR", "controls": ["ctrl6", "ctrl7", "ctrl8"]}
        }))
        .unwrap();

        CombinationTimeControl::new(combination_on_off, controls_for_combination).unwrap()
    }

    #[fixture]
    fn combination_control_setpoint(
        controls_for_combination: IndexMap<ArcStr, TimeControl>,
    ) -> CombinationTimeControl {
        let combination_setpoint: ControlCombinations = serde_json::from_value(json!({
            "main": {"operation": "AND", "controls": ["ctrl1", "ctrl2", "comb1"]},
            "comb1": {"operation": "MAX", "controls": ["ctrl4", "ctrl5"]}
        }))
        .unwrap();

        CombinationTimeControl::new(combination_setpoint, controls_for_combination).unwrap()
    }

    #[fixture]
    fn combination_control_req(
        controls_for_combination: IndexMap<ArcStr, TimeControl>,
    ) -> CombinationTimeControl {
        let combination_req: ControlCombinations = serde_json::from_value(json!({
            "main": {"operation": "AND", "controls": ["ctrl9", "comb1"]},
            "comb1": {"operation": "AND", "controls": ["ctrl4", "ctrl1"]}
        }))
        .unwrap();

        CombinationTimeControl::new(combination_req, controls_for_combination).unwrap()
    }

    #[fixture]
    fn combination_control_on_off_cost(
        controls_for_combination: IndexMap<ArcStr, TimeControl>,
    ) -> CombinationTimeControl {
        let combination_on_off_cost: ControlCombinations = serde_json::from_value(json!({
            "main": {"operation": "AND", "controls": ["ctrl1", "ctrl2", "comb1"]},
            "comb1": {"operation": "OR", "controls": ["ctrl3", "ctrl10"]}
        }))
        .unwrap();

        CombinationTimeControl::new(combination_on_off_cost, controls_for_combination).unwrap()
    }

    #[fixture]
    fn controls_for_target_charge(
        charge_control_for_combination: ChargeControl,
    ) -> IndexMap<ArcStr, TimeControl> {
        IndexMap::from([
            (
                "ctrl11".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, false, false, true, true, true, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl12".into(),
                TimeControl::Charge(charge_control_for_combination.into()),
            ),
            (
                "ctrl13".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, true, false, false, true, false, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
        ])
    }

    #[fixture]
    fn combination_control_target_charge(
        controls_for_target_charge: IndexMap<ArcStr, TimeControl>,
    ) -> CombinationTimeControl {
        CombinationTimeControl::new(
            serde_json::from_value(json!({
                "main": {"operation": "AND", "controls": ["ctrl11", "ctrl12"]},
            }))
            .unwrap(),
            controls_for_target_charge,
        )
        .unwrap()
    }

    #[fixture]
    fn combination_control_target_charge1(
        controls_for_target_charge: IndexMap<ArcStr, TimeControl>,
    ) -> CombinationTimeControl {
        CombinationTimeControl::new(
            serde_json::from_value(json!({
                "main": {"operation": "AND", "controls": ["ctrl11", "ctrl13"]},
            }))
            .unwrap(),
            controls_for_target_charge,
        )
        .unwrap()
    }

    #[fixture]
    fn simulation_time_for_combinations() -> SimulationTime {
        SimulationTime::new(0., 8., 1.)
    }

    #[fixture]
    fn controls_for_invalid_combinations(
        charge_control_for_combination: ChargeControl,
    ) -> IndexMap<ArcStr, TimeControl> {
        IndexMap::from([
            (
                "ctrl14".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, false, false, true, true, true, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl15".into(),
                TimeControl::Charge(charge_control_for_combination.into()),
            ),
            (
                "ctrl16".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, true, false, false, true, false, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
            (
                "ctrl17".into(),
                TimeControl::OnOff(
                    OnOffTimeControl::new(
                        [true, true, false, false, true, false, true, true]
                            .into_iter()
                            .map(Some)
                            .collect_vec(),
                        0,
                        1.,
                    )
                    .into(),
                ),
            ),
        ])
    }

    // this test is introduced in the Rust to test up-front validation of combinations
    #[rstest]
    fn test_invalid_combinations_caught_on_instantiation(
        controls_for_invalid_combinations: IndexMap<ArcStr, TimeControl>,
    ) {
        let invalid_combinations = [
            json!({
                "main": {"operation": "AND", "controls": ["ctrl15"]},
            }), // only one control referenced, regardless of operation
        ];

        for invalid_combination in invalid_combinations {
            assert!(CombinationTimeControl::new(
                serde_json::from_value(invalid_combination).unwrap(),
                controls_for_invalid_combinations.clone(),
            )
            .is_err());
        }
    }
}
