// This module provides objects to represent Infiltration and Ventilation.
// The calculations are based on Method 1 of BS EN 16798-7.

use crate::compare_floats::{max_of_2, min_of_2};
use crate::core::controls::time_control::{Control, OnOffTimeControl, SetpointTimeControl};
use crate::core::ductwork::Ductwork;
use crate::core::energy_supply::energy_supply::{EnergySupply, EnergySupplyConnection};
use crate::core::material_properties::AIR;
use crate::core::simulation_time::Timestep;
use crate::core::space_heat_demand::building_element::{pitch_class, HeatFlowDirection};
use crate::core::units::{
    celsius_to_kelvin, Orientation360, LITRES_PER_CUBIC_METRE, MILLIMETRES_IN_METRE,
    SECONDS_PER_HOUR, WATTS_PER_KILOWATT,
};
use crate::corpus::{CompletedVentilationLeaks, Controls, ReportingFlag};
use crate::input;
use crate::input::{
    BackDraughtProtection, BuildingElement, CombustionAirSupplySituation, CombustionApplianceType,
    CombustionFuelType, DuctShape, DuctType, ExtractFanDiameter, FlueGasExhaustSituation,
    InfiltrationVentilation as InfiltrationVentilationInput, MVHRLocation,
    MechVentData as MechVentDataInput, MechanicalVentilation as MechanicalVentilationInput,
    MechanicalVentilationDuctwork, MechanicalVentilationLeakageWhenStopped,
    SupplyAirFlowRateControlType, SupplyAirTemperatureControlType, TerrainClass,
    VentilationShieldClass, WindowPart as WindowPartInput, ZoneDictionary,
};
use crate::StringOrNumber;
use accurate::{sum::Sum2, traits::*};
use anyhow::{anyhow, bail, Error};
use approx::relative_eq;
use arcstr::ArcStr;
use argmin::{
    core::{CostFunction, Executor},
    solver::brent::BrentRoot,
};
use indexmap::IndexMap;
use itertools::Itertools;
use parking_lot::RwLock;
use serde::Serialize;
use std::borrow::Cow;
use std::collections::HashMap;
use std::fmt::{Display, Formatter};
use std::sync::{Arc, LazyLock};
use thiserror::Error;

fn p_a_ref() -> f64 {
    AIR.density_kg_per_m3()
}

//referenced for unimplementable LOAD arm further down in module - remove following directive when this is implemented
#[allow(dead_code)]
fn c_a() -> f64 {
    AIR.specific_heat_capacity_kwh()
}

// (Default values from BS EN 16798-7, Table 11)
// Coefficient to take into account stack effect in airing calculation in (m/s)/(m*K)
const _C_STACK: f64 = 0.0035;
// Coefficient to take into account wind speed in airing calculation in 1/(m/s)
const _C_WND: f64 = 0.001;
// Gravitational constant in m/s2
const G: f64 = 9.81;
//Room temperature in degrees K
const T_E_REF: f64 = 293.15;
//Absolute zero in degrees K
//referenced for unimplementable LOAD arm further down in module - remove following directive when this is implemented
#[allow(dead_code)]
const T_0_ABS: f64 = 273.15;

/// Upper pressure difference of the measurements the stopped-fan leakage
/// coefficients are fitted to (Pa).
const STOPPED_FAN_FIT_PRESSURE_MAX: f64 = 30.0;

/// Air flow exponent the outward stopped-fan flow is continued at above the fitted
/// range. BS EN 16798-7:2017 covers no such path, so this follows one of its cases
/// by analogy: Section B.3.2.2 gives 0,5 for vents, air terminal devices and
/// windows, and Section B.3.3.14 gives 0,667 for envelope leaks, which Leaks uses.
/// The purpose-made value is taken because a pressure difference large enough to
/// leave the fitted range behind holds a back-draught device open, so the path is
/// an orifice rather than a crack. That reasoning is why the continuation is
/// outward only: the same pressure seals the device against air coming the other
/// way, and every measured inward exponent is below this value in any case.
const STOPPED_FAN_FLOW_EXPONENT_TURBULENT: f64 = 0.5;

/// Power-law coefficients for air flow through a stopped extract fan.
///
/// Flow is given by Q = C * |delta_p| ** n, with Q in l/s and delta_p in Pa, and
/// is fitted separately in each direction.
#[derive(Clone, Copy, Debug)]
struct StoppedFanLeakageCoefficients {
    flow_coeff_outward: f64,
    flow_exponent_outward: f64,
    flow_coeff_inward: f64,
    flow_exponent_inward: f64,
}

/// Air flow through an intermittent extract fan held stationary, as Q = C |dp| ** n
/// with Q in l/s and dp in Pa, fitted to measurements over 5-30 Pa in each
/// direction. Accuracy below 5 Pa is not established by those measurements, and most
/// time steps fall there.
///
/// Fans are keyed on back-draught protection and diameter, and each direction has
/// its own pair: a back-draught device opens to air leaving the dwelling and seals
/// against wind pushing air in, so only an undampered fan leaks equally both ways.
/// The 150 mm values rest on one or two units each and are provisional.
///
/// The two diameters are looked up rather than interpolated between. What separates
/// them is the seal geometry of the devices measured rather than the size of the air
/// path: the coefficients differ by a factor of 6.07 for the internal damper against
/// an area ratio of 2.25, and the exponents move in opposite directions with size
/// depending on flow direction. A fan of any other size takes the nearer of the two.
static STOPPED_FAN_LEAKAGE_COEFFICIENTS: LazyLock<
    HashMap<(BackDraughtProtection, ExtractFanDiameter), StoppedFanLeakageCoefficients>,
> = LazyLock::new(|| {
    HashMap::from([
        (
            (
                BackDraughtProtection::InternalDamper,
                ExtractFanDiameter::Diameter100mm,
            ),
            StoppedFanLeakageCoefficients {
                flow_coeff_outward: 0.27,
                flow_exponent_outward: 0.63,
                flow_coeff_inward: 0.24,
                flow_exponent_inward: 0.62,
            },
        ),
        (
            (
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter100mm,
            ),
            StoppedFanLeakageCoefficients {
                flow_coeff_outward: 0.69,
                flow_exponent_outward: 0.92,
                flow_coeff_inward: 0.25,
                flow_exponent_inward: 0.61,
            },
        ),
        (
            (
                BackDraughtProtection::None,
                ExtractFanDiameter::Diameter100mm,
            ),
            StoppedFanLeakageCoefficients {
                flow_coeff_outward: 1.88,
                flow_exponent_outward: 0.56,
                flow_coeff_inward: 1.88,
                flow_exponent_inward: 0.56,
            },
        ),
        (
            (
                BackDraughtProtection::InternalDamper,
                ExtractFanDiameter::Diameter150mm,
            ),
            StoppedFanLeakageCoefficients {
                flow_coeff_outward: 1.64,
                flow_exponent_outward: 0.68,
                flow_coeff_inward: 1.27,
                flow_exponent_inward: 0.48,
            },
        ),
        (
            (
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter150mm,
            ),
            StoppedFanLeakageCoefficients {
                flow_coeff_outward: 1.69,
                flow_exponent_outward: 1.04,
                flow_coeff_inward: 1.01,
                flow_exponent_inward: 0.57,
            },
        ),
        // Fans without back-draught protection are only made in the smaller size, so no
        // 150 mm coefficients exist. Input validation rejects that combination.
    ])
});

/// Discharge coefficient for windows (BS EN 16798-7:2017 Section B.3.2.1).
const C_D_WINDOW: f64 = 0.67;
/// Flow exponent for windows (BS EN 16798-7:2017 Section B.3.2.2).
const N_W_WINDOW: f64 = 0.5;
/// Number of divisions applied to each openable section of a window
/// (BS EN 16798-7:2017 Annex B.3.3.10). Each section is internally split into
/// _N_W_DIV + 1 equal-height divisions for the bidirectional flow calculation
/// (equation 55). The standard treats this as a nationally-set value; the UK
/// methodology uses the Annex B recommended value of 1.
const N_W_DIV: usize = 1;

// In Python this is defined in InfiltrationVentilation.calculate_internal_reference_pressure
const INTERVAL_EXPANSION_LIST: [f64; 9] = [1., 5., 10., 15., 20., 40., 50., 100., 200.];

/// Calculate pressure difference between the exterior and the interior of the dwelling
/// for a flow path (at it's elevavation above the vent zone floor)
/// Arguments:
/// * `h_path` - height of air flow path (m)
/// * `c_p_path` - wind pressure coefficient
/// * `u_site` - wind velocity at zone level (m/s)
/// * `t_e` - external air temperature (K)
/// * `t_z` - thermal zone air temperature (K)
/// * `p_z_ref` - internal reference pressure (Pa)
fn calculate_pressure_difference_at_an_airflow_path(
    h_path: f64,
    c_p_path: f64,
    u_site: f64,
    t_e: f64,
    t_z: f64,
    p_z_ref: f64,
) -> f64 {
    let p_e_path = p_a_ref() * T_E_REF / t_e * (0.5 * c_p_path * u_site.powi(2) - h_path * G); //(5)
    let p_z_path = p_z_ref - p_a_ref() * h_path * G * T_E_REF / t_z; //(6)

    // TODO (from Python): Investigate why, due to differences in internal temperature, these values are different in
    // Windows implementation when compared to Linux
    if relative_eq!(p_e_path, p_z_path, epsilon = 1e-12, max_relative = 1e-9) {
        0.
    } else {
        p_e_path - p_z_path // (4)
    }
}

/// Convert infiltration rate from ach to m^3/s
fn air_change_rate_to_flow_rate(air_change_rate: f64, zone_volume: f64) -> f64 {
    air_change_rate * zone_volume / SECONDS_PER_HOUR as f64
}

/// Table B.3 fuel flow factors
/// Arguments:
/// fuel_type -- options are 'wood', 'gas', 'oil' or 'coal'.
/// appliance_type -- options are 'open_fireplace', 'closed_with_fan',
/// open_gas_flue_balancer', 'open_gas_kitchen_stove', 'open_gas_fire' or 'closed_fire'
fn get_fuel_flow_factor(
    fuel_type: CombustionFuelType,
    appliance_type: CombustionApplianceType,
) -> f64 {
    match (fuel_type, appliance_type) {
        (CombustionFuelType::Wood, CombustionApplianceType::OpenFireplace) => 2.8,
        (CombustionFuelType::Gas, CombustionApplianceType::ClosedWithFan) => 0.38,
        (CombustionFuelType::Gas, CombustionApplianceType::OpenGasFlueBalancer) => 0.78,
        (CombustionFuelType::Gas, CombustionApplianceType::OpenGasKitchenStove) => 3.35,
        (CombustionFuelType::Gas, CombustionApplianceType::OpenGasFire) => 3.35,
        (CombustionFuelType::Oil, CombustionApplianceType::ClosedFire) => 0.32,
        (CombustionFuelType::Coal, CombustionApplianceType::ClosedFire) => 0.52,
        (_, _) => panic!("Invalid combination of fuel and appliance types ({fuel_type:?} and {appliance_type:?}."),
    }
}

/// Interpreted from Table B.2 from BS EN 16798-7, get the appliance system factor
/// for a combustion appliance.
/// Arguments:
/// supply_situation -- Combustion air supply situation: 'room_air' or 'outside'
/// exhaust_situation -- flue gas exhaust situation: 'into_room', 'into_separate_duct' or 'into_mech_vent'
fn get_appliance_system_factor(
    supply_situation: CombustionAirSupplySituation,
    exhaust_situation: FlueGasExhaustSituation,
) -> f64 {
    match (supply_situation, exhaust_situation) {
        (CombustionAirSupplySituation::Outside, _) => 0.,
        (CombustionAirSupplySituation::RoomAir, FlueGasExhaustSituation::IntoRoom) => 0.,
        (CombustionAirSupplySituation::RoomAir, FlueGasExhaustSituation::IntoSeparateDuct) => 1.,
        (CombustionAirSupplySituation::RoomAir, FlueGasExhaustSituation::IntoMechVent) => {
            panic!("Invalid combination of supply situation ({supply_situation:?}) and exhaust situation ({exhaust_situation:?})")
        }
    }
}

/// Adjust air density for altitude above sea level.
/// Arguments:
/// altitude -- altitude above sea level (m)
fn adjust_air_density_for_altitude(altitude: f64) -> f64 {
    p_a_ref() * (1. - ((0.00651 * altitude) / 293.)).powf(4.255)
}

/// Recalculate air density based on the current temperature
/// Arguments:
/// temperature -- temperature to adjust (K)
/// air_density_adjusted_for_alt - The air density after adjusting for altitude (Kg/m3)
fn air_density_at_temp(temperature: f64, air_density_adjusted_for_alt: f64) -> f64 {
    T_E_REF / temperature * air_density_adjusted_for_alt
}

/// Converts volume air flow rate (qv) to mass air flow rate (qm).
/// (Equations 65 & 66 from BS EN 16798-7)
/// Arguments:
/// qv_in -- volume flow rate of air entering the dwelling
/// qv_out -- volume flow rate of air leaving the dwelling
/// T_e -- External air temperature (K)
/// T_e -- Thermal zone air temperature (K)
/// p_a_alt -- The air density after adjusting for altitude (Kg/m3)
fn convert_to_mass_air_flow_rate(
    qv_in: f64,
    qv_out: f64,
    t_e: f64,
    t_z: f64,
    p_a_alt: f64,
) -> (f64, f64) {
    let qm_in = convert_volume_flow_rate_to_mass_flow_rate(qv_in, t_e, p_a_alt);
    let qm_out = convert_volume_flow_rate_to_mass_flow_rate(qv_out, t_z, p_a_alt);
    (qm_in, qm_out)
}

/// Convert volume flow rate in m3/hr to mass flow rate in kg/hr, at temperature in Kelvin
/// Arguments:
/// qv -- volume flow rate (m3/h)
/// temperature -- air temperature (K)
/// p_a_alt -- The air density after adjusting for altitude (Kg/m3)
fn convert_volume_flow_rate_to_mass_flow_rate(qv: f64, temperature: f64, p_a_alt: f64) -> f64 {
    qv * air_density_at_temp(temperature, p_a_alt)
}

/// Convert mass flow rate in kg/hr to volume flow rate in m3/hr, at temperature in Kelvin
/// Arguments:
/// qm -- mass flow rate (Kg/h)
/// temperature -- air temperature (K)
/// p_a_alt -- The air density after adjusting for altitude (Kg/m3)
fn convert_mass_flow_rate_to_volume_flow_rate(qm: f64, temperature: f64, p_a_alt: f64) -> f64 {
    qm / air_density_at_temp(temperature, p_a_alt)
}

/// Retrieves the roughness parameters and calculates the roughness coefficient (CR)
///     based on the terrain type and height of airflow path.
///
///     Args:
///     * `terrain_class` - The terrain type ('OpenWater', 'OpenField', 'Suburban', 'Urban').
///     * `z` - Height of airflow path relative to the ground (m).
///
///    Returns:
///        float: Calculated roughness coefficient CR.
fn terrain_class_to_roughness_coeff(terrain: &TerrainClass, z: f64) -> f64 {
    let (kr, z0, zmin) = match terrain {
        TerrainClass::OpenWater => (0.17, 0.01, 2.),
        TerrainClass::OpenField => (0.19, 0.05, 4.),
        TerrainClass::Suburban => (0.22, 0.3, 8.),
        TerrainClass::Urban => (0.24, 1.0, 16.),
    };

    // ensure z is at least zmin
    let z = z.max(zmin);

    // calculate the roughness coefficient
    kr * (z / z0).ln()
}

/// Meteorological wind speed at 10 m corrected to reference wind speed at zone level of the dwelling
/// Arguments:
/// C_rgh_site -- roughness coefficient at building site
/// u_10 -- wind velocity at 10m (m/s)
/// C_top_site -- topography coefficient at building site
/// C_rgh_met -- roughness coefficient at 10m depending on meteorological station
/// C_top_met -- topography coefficient at building height depending on meteorological station
fn wind_speed_at_zone_level(
    c_rgh_site: f64,
    u_10: f64,
    c_top_site: Option<f64>,
    c_rgh_met: Option<f64>,
    c_top_met: Option<f64>,
) -> f64 {
    let (c_top_site, c_rgh_met, c_top_met) = (
        c_top_site.unwrap_or(1.),
        c_rgh_met.unwrap_or(1.),
        c_top_met.unwrap_or(1.),
    );

    ((c_rgh_site * c_top_site) / (c_rgh_met * c_top_met)) * u_10
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum FacadeDirection {
    Roof,
    Roof10,
    Roof10_30,
    Roof30,
    WindSeg1,
    WindSeg2,
    WindSeg3,
    WindSeg4,
    WindSeg5,
}

/// Gets direction of the facade from pitch and orientation
/// Arguments:
/// f_cross -- boolean, dependent on if cross ventilation is possible or not
/// orientation -- orientation of the facade (degrees)
/// pitch -- pitch of the facade (degrees)
/// wind_direction -- direction the wind is blowing (degrees)
/// There are now eight wind angle segments but the pressure coefficients
/// associated to these segments are symmetric around 180 degrees so we can
/// continue to use the same orientation_difference method with five
/// segments as follows:
///     wind_seg1 0 - 22.5 degrees
///     wind_seg2 22.5 - 67.5 degrees
///     wind_seg3 67.5 - 112.5 degrees
///     wind_seg4 112.5 - 157.5 degrees
///     wind_seg5 157.5 - 180 degrees
/// these replace Windward and Leeward from EN 16798-7
fn get_facade_direction(
    f_cross: bool,
    orientation: Orientation360,
    pitch: f64,
    wind_direction: Orientation360,
) -> anyhow::Result<FacadeDirection> {
    Ok(if f_cross {
        if pitch < 10. {
            FacadeDirection::Roof10
        } else if pitch <= 30. {
            FacadeDirection::Roof10_30
        } else if pitch < 60. {
            FacadeDirection::Roof30
        } else {
            let orientation_diff =
                Orientation360::orientation_difference(orientation, wind_direction);
            if orientation_diff <= 22.5 {
                FacadeDirection::WindSeg1
            } else if orientation_diff <= 67.5 {
                FacadeDirection::WindSeg2
            } else if orientation_diff <= 112.5 {
                FacadeDirection::WindSeg3
            } else if orientation_diff <= 157.5 {
                FacadeDirection::WindSeg4
            } else {
                FacadeDirection::WindSeg5
            }
        }
    } else if pitch < 60. {
        FacadeDirection::Roof
    } else {
        let orientation_diff = Orientation360::orientation_difference(orientation, wind_direction);
        if orientation_diff <= 22.5 {
            FacadeDirection::WindSeg1
        } else if orientation_diff <= 67.5 {
            FacadeDirection::WindSeg2
        } else if orientation_diff <= 112.5 {
            FacadeDirection::WindSeg3
        } else if orientation_diff <= 157.5 {
            FacadeDirection::WindSeg4
        } else {
            FacadeDirection::WindSeg5
        }
    })
}

// we split the python get_c_p_path method into two methods below:
fn get_pressure_coefficient_from_pitch_and_orientation(
    f_cross: bool,
    shield_class: VentilationShieldClass,
    z: f64,
    wind_direction: Orientation360,
    orientation: Orientation360,
    pitch: f64,
) -> anyhow::Result<f64> {
    let facade_direction = get_facade_direction(f_cross, orientation, pitch, wind_direction)?;
    get_pressure_coefficient(f_cross, shield_class, z, facade_direction)
}

/// wind pressure coefficients are based on AIVC Technical Note 44
/// Arguments:
/// * `f_cross` - boolean, dependent on if cross ventilation is possible or not
/// * `shield_class` - indicates exposure to wind
/// * `z` - height of air flow path relative to ground (m)
/// * `wind_direction` - direction the wind is blowing (degrees)
/// * `orientation` - orientation of the facade (degrees)
/// * `pitch` - pitch of the facade (degrees)
/// * `facade_direction` - direction of the facade (from get_facade_direction or manual entry)
fn get_pressure_coefficient(
    f_cross: bool,
    shield_class: VentilationShieldClass,
    z: f64,
    facade_direction: FacadeDirection,
) -> anyhow::Result<f64> {
    Ok(if f_cross {
        if z < 15. {
            match shield_class {
                VentilationShieldClass::Open => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.7,
                    FacadeDirection::WindSeg2 => 0.35,
                    FacadeDirection::WindSeg3 => -0.5,
                    FacadeDirection::WindSeg4 => -0.4,
                    FacadeDirection::WindSeg5 => -0.2,
                    FacadeDirection::Roof10 => -0.60,
                    FacadeDirection::Roof10_30 => -0.50,
                    FacadeDirection::Roof30 => -0.38,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
                VentilationShieldClass::Normal => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.4,
                    FacadeDirection::WindSeg2 => 0.1,
                    FacadeDirection::WindSeg3 => -0.3,
                    FacadeDirection::WindSeg4 => -0.35,
                    FacadeDirection::WindSeg5 => -0.2,
                    FacadeDirection::Roof10 => -0.50,
                    FacadeDirection::Roof10_30 => -0.45,
                    FacadeDirection::Roof30 => -0.43,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
                VentilationShieldClass::Shielded => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.2,
                    FacadeDirection::WindSeg2 => 0.05,
                    FacadeDirection::WindSeg3 => -0.25,
                    FacadeDirection::WindSeg4 => -0.3,
                    FacadeDirection::WindSeg5 => -0.25,
                    FacadeDirection::Roof10 => -0.48,
                    FacadeDirection::Roof10_30 => -0.40,
                    FacadeDirection::Roof30 => -0.3,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
            }
        // Above 15m we currently only have a single set of coefficients.
        // We preserve the split by exposure type here, for future update to values.
        // Coefficient data currently has only a single value for (flat) roofs
        // and so that is applied here to all roof pitches for now.
        } else if (15. ..50.).contains(&z) {
            match shield_class {
                VentilationShieldClass::Open => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.49,
                    FacadeDirection::WindSeg2 => 0.24,
                    FacadeDirection::WindSeg3 => -0.61,
                    FacadeDirection::WindSeg4 => -0.47,
                    FacadeDirection::WindSeg5 => -0.34,
                    FacadeDirection::Roof10 => -0.61,
                    FacadeDirection::Roof10_30 => -0.61,
                    FacadeDirection::Roof30 => -0.61,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
                VentilationShieldClass::Normal => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.49,
                    FacadeDirection::WindSeg2 => 0.24,
                    FacadeDirection::WindSeg3 => -0.61,
                    FacadeDirection::WindSeg4 => -0.47,
                    FacadeDirection::WindSeg5 => -0.34,
                    FacadeDirection::Roof10 => -0.61,
                    FacadeDirection::Roof10_30 => -0.61,
                    FacadeDirection::Roof30 => -0.61,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
                VentilationShieldClass::Shielded => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.49,
                    FacadeDirection::WindSeg2 => 0.24,
                    FacadeDirection::WindSeg3 => -0.61,
                    FacadeDirection::WindSeg4 => -0.47,
                    FacadeDirection::WindSeg5 => -0.34,
                    FacadeDirection::Roof10 => -0.61,
                    FacadeDirection::Roof10_30 => -0.61,
                    FacadeDirection::Roof30 => -0.61,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
            }
        } else {
            // In python this is an elif z >= 50.
            match shield_class {
                VentilationShieldClass::Open => match facade_direction {
                    FacadeDirection::WindSeg1 => 0.49,
                    FacadeDirection::WindSeg2 => 0.24,
                    FacadeDirection::WindSeg3 => -0.61,
                    FacadeDirection::WindSeg4 => -0.47,
                    FacadeDirection::WindSeg5 => -0.34,
                    FacadeDirection::Roof10 => -0.61,
                    FacadeDirection::Roof10_30 => -0.61,
                    FacadeDirection::Roof30 => -0.61,
                    _ => bail!("Invalid combination of shield_class and facade_direction"),
                },
                _ => bail!("Invalid combination of shield_class and facade_direction"),
            }
        }
    } else {
        match facade_direction {
            FacadeDirection::WindSeg1 => 0.05,
            FacadeDirection::WindSeg2 => 0.05,
            FacadeDirection::WindSeg3 => -0.05,
            FacadeDirection::WindSeg4 => -0.05,
            FacadeDirection::WindSeg5 => -0.05,
            FacadeDirection::Roof => 0.,
            _ => bail!("Invalid combination of shield_class and facade_direction"),
        }
    })
}

/// this is our implementation of the numpy sign function
/// we might get precision issues with numbers really close to 0
fn sign(value: f64) -> i8 {
    if value < 0. {
        -1
    } else if value == 0. {
        0
    } else {
        1
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub(crate) enum MechVentType {
    #[serde(rename = "Intermittent MEV")]
    IntermittentMev,
    #[serde(rename = "Centralised continuous MEV")]
    CentralisedContinuousMev,
    #[serde(rename = "Decentralised continuous MEV")]
    DecentralisedContinuousMev,
    #[serde(rename = "MVHR")]
    Mvhr,
    #[serde(rename = "Positive input ventilation")]
    PositiveInputVentilation,
}

impl Display for MechVentType {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{}",
            serde_json::to_value(self).unwrap().as_str().unwrap()
        )
    }
}

impl MechVentType {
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

    /// Flow change coefficients for different mechanical ventilation types, giving each
    /// type's fan flow sensitivity to back pressure (l/s per Pa). Values other than MVHR
    /// are generic defaults representative of each ventilation type.
    fn flow_change_coefficients(&self) -> f64 {
        match self {
            // Mean flow sensitivity to back pressure measured across UK-market MVHR products (l/s per Pa)
            Self::Mvhr => 0.27,
            Self::CentralisedContinuousMev => 0.5,
            Self::DecentralisedContinuousMev => 0.1,
            Self::IntermittentMev => 0.5,
            Self::PositiveInputVentilation => 0.1,
        }
    }
}

impl From<input::MechVentData> for MechVentType {
    fn from(value: input::MechVentData) -> Self {
        match value {
            input::MechVentData::Mvhr { .. } => Self::Mvhr,
            input::MechVentData::IntermittentMev { .. } => Self::IntermittentMev,
            input::MechVentData::CentralisedContinuousMev { .. } => Self::CentralisedContinuousMev,
            input::MechVentData::DecentralisedContinuousMev { .. } => {
                Self::DecentralisedContinuousMev
            }
            input::MechVentData::PositiveInputVentilation { .. } => Self::PositiveInputVentilation,
        }
    }
}

#[derive(Debug)]
pub(crate) struct Window {
    orientation: Orientation360,
    pitch: f64,
    on_off_ctrl_obj: Option<Arc<OnOffTimeControl>>,
    _altitude: f64,
    p_a_alt: f64,
    window_parts: Vec<WindowPart>,
}

impl Window {
    /// Construct a Window unit.
    /// Arguments:
    ///     window_part_list -- list of openable-section input dicts, each with
    ///        keys `free_area_height`, `mid_height`, `max_window_open_area`.
    ///     orientation -- orientation of the window element itself (the plane the
    ///        openable sections lie in), used to select the wind pressure coefficient.
    ///     pitch -- pitch of the window element itself (the plane the openable
    ///        sections lie in), used to select the wind pressure coefficient.
    ///     altitude -- altitude of dwelling above sea level (m).
    ///     on_off_ctrl_obj -- control determining whether the openable sections
    ///       are available to open (None ⇒ shut).
    ///     ventilation_zone_base_height -- base height of the ventilation zone.
    pub(crate) fn new(
        window_part_list: Vec<WindowPartInput>,
        orientation: Orientation360,
        pitch: f64,
        altitude: f64,
        on_off_ctrl_obj: Option<Arc<OnOffTimeControl>>,
        ventilation_zone_base_height: f64,
    ) -> Self {
        Self {
            orientation,
            pitch,
            on_off_ctrl_obj,
            _altitude: altitude,
            p_a_alt: adjust_air_density_for_altitude(altitude),
            window_parts: window_part_list
                .iter()
                .map(|window_part_input| {
                    WindowPart::new(
                        window_part_input.free_area_height,
                        window_part_input.mid_height,
                        window_part_input.max_window_open_area,
                        ventilation_zone_base_height,
                    )
                })
                .collect(),
        }
    }

    /// Return R_w_arg with the unit's open/shut control applied: a missing
    fn r_w_arg_effective(&self, r_w_arg: f64, simtime: Timestep) -> f64 {
        match &self.on_off_ctrl_obj {
            None => 0.,
            Some(control) => {
                if !control.is_on(simtime) {
                    0.
                } else {
                    r_w_arg
                }
            }
        }
    }
    ///       Sum airflow entering and leaving across all openable sections of the
    ///      window unit (equations 56 and 57 of BS EN 16798-7).
    ///        Arguments:
    ///          wind_direction -- direction wind is blowing from, clockwise from North.
    ///            u_site -- wind velocity at zone level (m/s).
    ///           T_e -- external air temperature (K).
    ///           T_z -- thermal zone air temperature (K).
    ///           p_z_ref -- internal reference pressure (Pa).
    ///           f_cross -- whether cross ventilation is possible.
    ///           shield_class -- indicates exposure to wind.
    ///           R_w_arg -- ratio of window opening (0-1).
    fn calculate_flow_from_internal_p(
        &self,
        wind_direction: Orientation360,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        p_z_ref: f64,
        f_cross: bool,
        shield_class: VentilationShieldClass,
        r_w_arg: Option<f64>,
        simtime: Timestep,
    ) -> anyhow::Result<(f64, f64)> {
        let r = self.r_w_arg_effective(r_w_arg.unwrap_or(0.), simtime);
        let mut qv_in_through_window_opening = 0.0;
        let mut qv_out_through_window_opening = 0.0;
        for part in &self.window_parts {
            let (qv_in_part, qv_out_part) = part.calculate_flow_from_internal_p(
                wind_direction,
                u_site,
                t_e,
                t_z,
                p_z_ref,
                f_cross,
                shield_class,
                r,
                self.orientation,
                self.pitch,
            )?;
            qv_in_through_window_opening += qv_in_part;
            qv_out_through_window_opening += qv_out_part;
        }
        let (qm_in_through_window_opening, qm_out_through_window_opening) =
            convert_to_mass_air_flow_rate(
                qv_in_through_window_opening,
                qv_out_through_window_opening,
                t_e,
                t_z,
                self.p_a_alt,
            );
        anyhow::Ok((qm_in_through_window_opening, qm_out_through_window_opening))
    }
}

#[derive(Clone, Debug)]
struct WindowPart {
    a_w_max: f64,
    z: f64,
    divisions: Vec<WindowDivision>,
}

impl WindowPart {
    /// Construct a WindowPart object
    /// Argument:
    ///     midheight -- Mid-height of the window
    ///     free_area_height -- free area height of the window
    ///     max_opening_area -- the section's openable area ignoring frame (m²).
    ///     window_part_number -- The identifying number of the window part
    fn new(
        free_area_height: f64,
        midheight: f64,
        max_opening_area: f64,
        ventilation_zone_base_height: f64,
    ) -> Self {
        Self {
            a_w_max: max_opening_area,
            z: midheight + ventilation_zone_base_height,
            divisions: (1..(N_W_DIV + 2))
                .map(|j| {
                    WindowDivision::new(
                        midheight,
                        free_area_height,
                        j,
                        ventilation_zone_base_height,
                    )
                })
                .collect::<Vec<WindowDivision>>(),
        }
    }

    ///Open area of this section (equation 40 of BS EN 16798-7).
    //
    //        Arguments:
    //           R_w_arg -- ratio of window opening (0-1).
    fn calculate_open_area(&self, r_w_arg: f64) -> f64 {
        r_w_arg * self.a_w_max
    }

    /// Flow coefficient C_w for this openable section (equation 54).
    /// Arguments:
    ///     r_w_arg -- ratio of window opening (0-1).
    fn calculate_flow_coeff(&self, r_w_arg: f64) -> f64 {
        let a_w = self.calculate_open_area(r_w_arg);
        3600. * C_D_WINDOW * a_w * (2. / p_a_ref()).powf(N_W_WINDOW)
    }

    /// Sum positive (entering) and negative (leaving) volume airflows across
    /// this section's virtual divisions, before mass conversion.
    /// Arguments:
    ///     wind_direction -- direction wind is blowing from, clockwise from North.
    ///     u_site -- wind velocity at zone level (m/s).
    ///     T_e -- external air temperature (K).
    ///     T_z -- thermal zone air temperature (K).
    ///     p_z_ref -- internal reference pressure (Pa).
    ///     f_cross -- whether cross ventilation is possible.
    ///     shield_class -- indicates exposure to wind.
    ///     R_w_arg -- ratio of window opening (0-1).
    ///     orientation -- orientation of the parent window element itself (the plane
    ///         the openable section lies in), used to select the wind pressure coefficient.
    ///     pitch -- pitch of the parent window element itself (the plane the openable
    ///         section lies in), used to select the wind pressure coefficient.
    ///
    fn calculate_flow_from_internal_p(
        &self,
        wind_direction: Orientation360,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        p_z_ref: f64,
        f_cross: bool,
        shield_class: VentilationShieldClass,
        r_w_arg: f64,
        orientation: Orientation360,
        pitch: f64,
    ) -> anyhow::Result<(f64, f64)> {
        let pressure_coefficient_path = get_pressure_coefficient_from_pitch_and_orientation(
            f_cross,
            shield_class,
            self.z,
            wind_direction,
            orientation,
            pitch,
        )?;
        let c_w_path = self.calculate_flow_coeff(r_w_arg);
        let mut q_in = 0.0;
        let mut q_out = 0.0;

        for division in &self.divisions {
            let air_flow = division.calculate_ventilation_through_windows_using_internal_p(
                u_site,
                t_e,
                t_z,
                c_w_path,
                p_z_ref,
                pressure_coefficient_path,
            );
            if air_flow >= 0.0 {
                q_in += air_flow;
            } else {
                q_out += air_flow;
            }
        }
        Ok((q_in, q_out))
    }
}

#[derive(Clone, Copy, Debug)]
struct WindowDivision {
    _h_w_path: f64,
    _h_w_fa: f64,
    _h_w_div_path: f64,
    _z: f64,
}

impl WindowDivision {
    pub fn new(
        midheight: f64,
        free_area_height: f64,
        division_number: usize,
        ventilation_zone_base_height: f64,
    ) -> Self {
        let h_w_div_path = WindowDivision::calculate_height_for_delta_p_w_div_path(
            midheight,
            free_area_height,
            division_number,
        );
        Self {
            _h_w_path: midheight,
            _h_w_fa: free_area_height,
            _h_w_div_path: h_w_div_path,
            _z: midheight + ventilation_zone_base_height,
        }
    }

    // Mid-height of division j within its parent openable section (equation 55 of BS EN 16798-7).
    /// Arguments:
    ///     j -- 1-based index of the division.
    fn calculate_height_for_delta_p_w_div_path(
        midheight: f64,
        free_area_height: f64,
        division_number: usize,
    ) -> f64 {
        midheight - free_area_height / 2.0
            + free_area_height / (2 * (N_W_DIV + 1)) as f64
            + (free_area_height / (N_W_DIV + 1) as f64) * (division_number - 1) as f64
    }

    ///Airflow through this division from the internal reference pressure (equation 53).
    ///Arguments:
    ///    u_site -- wind velocity at zone level (m/s).
    ///    T_e -- external air temperature (K).
    ///    T_z -- thermal zone air temperature (K).
    ///    C_w_path -- flow coefficient of the parent openable section.
    ///    p_z_ref -- internal reference pressure (Pa).
    ///    C_p_path -- wind pressure coefficient at this division's height.
    ///     
    fn calculate_ventilation_through_windows_using_internal_p(
        &self,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        c_w_path: f64,
        p_z_ref: f64,
        c_p_path: f64,
    ) -> f64 {
        let delta_p_path = calculate_pressure_difference_at_an_airflow_path(
            self._h_w_div_path,
            c_p_path,
            u_site,
            t_e,
            t_z,
            p_z_ref,
        );

        c_w_path / (N_W_DIV + 1) as f64
            * delta_p_path.signum()
            * delta_p_path.abs().powf(N_W_WINDOW)
    }
}

#[derive(Debug)]
pub(crate) struct Vent {
    h_path: f64,
    a_vent: f64,
    delta_p_vent_ref: f64,
    orientation: Orientation360,
    pitch: f64,
    _altitude: f64,
    n_vent: f64,
    c_d_vent: f64,
    p_a_alt: f64,
    z: f64,
    // NOTE - in Python we have C_vent_path as an instance variable but here we calculate it when needed instead
}

impl Vent {
    /// Construct a Vent object
    ///
    /// Arguments:
    ///    midheight -- mid-height of air flow path relative to ventilation zone (m)
    ///    area - Equivalent area of a vent (cm2)
    ///    delta_p_vent_ref -- reference pressure difference for vent (Pa)
    ///    orientation -- The orientation of the vent (degrees)
    ///    pitch -- The pitch of the vent (degrees)
    ///    altitude -- altitude of dwelling above sea level (m)
    ///
    /// Method:
    ///    - Based on Section 6.4.3.6 Airflow through vents from BS EN 16798-7
    pub(crate) fn new(
        midheight: f64,
        area: f64,
        delta_p_vent_ref: f64,
        orientation: Orientation360,
        pitch: f64,
        altitude: f64,
        ventilation_zone_base_height: f64, // TODO: added as part of the 0.32 migration, still WIP
    ) -> Self {
        Self {
            h_path: midheight,
            a_vent: area,
            delta_p_vent_ref,
            orientation,
            pitch,
            _altitude: altitude,
            n_vent: 0.5, // Flow exponent for vents based on Section B.3.2.2 from BS EN 16798-7
            c_d_vent: 0.6, // Discharge coefficient of vents based on B.3.2.1 from BS EN 16798-7
            p_a_alt: adjust_air_density_for_altitude(altitude),
            z: midheight + ventilation_zone_base_height,
        }
    }

    /// The vent opening free area A_vent for a vent
    /// Arguments:
    /// * `r_v_arg` - ratio of vent opening (0-1)
    fn calculate_vent_opening_free_area(&self, r_v_arg: f64) -> f64 {
        r_v_arg * self.a_vent
    }

    /// The airflow coefficient of the vent calculated from equivalent area A_vent_i
    /// according to EN 13141-1 and EN 13141-2.
    /// Based on Equation 59 from BS EN 16798-7.
    fn calculate_flow_coeff_for_vent(&self, r_v_arg: f64) -> f64 {
        // NOTE: The standard does not define what the below 3600 and 10000 are.

        let a_vent = self.calculate_vent_opening_free_area(r_v_arg);
        (3600. / 10000.)
            * self.c_d_vent
            * a_vent
            * (2. / p_a_ref()).powf(0.5)
            * (1. / self.delta_p_vent_ref).powf(self.n_vent - 0.5)
    }

    /// Calculate the airflow through vents from internal pressure
    /// Arguments:
    /// * `u_site` - wind velocity at zone level (m/s)
    /// * `t_e` - external air temperature (K)
    /// * `t_z` -- thermal zone air temperature (K)
    /// * `c_vent_path` - wind pressure coefficient at height of the vent
    /// * `c_p_path` - wind pressure coefficient at the height of the window part
    /// * `p_z_ref` - internal reference pressure (Pa)
    fn calculate_ventilation_through_vents_using_internal_p(
        &self,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        c_vent_path: f64,
        c_p_path: f64,
        p_z_ref: f64,
    ) -> f64 {
        // Pressure_difference at the vent level
        let delta_p_path = calculate_pressure_difference_at_an_airflow_path(
            self.h_path,
            c_p_path,
            u_site,
            t_e,
            t_z,
            p_z_ref,
        );

        // Air flow rate for each couple of height and wind pressure coeficient associated with vents.
        // Based on Equation 58
        c_vent_path * sign(delta_p_path) as f64 * delta_p_path.abs().powf(self.n_vent)
    }

    /// Calculate the airflow through vents from internal pressure
    ///
    /// Arguments:
    /// * `wind_direction` - direction wind is blowing from, in clockwise degrees from North
    /// * `u_site` - wind velocity at zone level (m/s)
    /// * `t_e` - external air temperature (K)
    /// * `t_z` - thermal zone air temperature (K)
    /// * `p_z_ref` - internal reference pressure (Pa)
    /// * `f_cross` - boolean, dependent on if cross ventilation is possible or not
    /// * `shield_class` - indicates exposure to wind
    /// * `r_v_arg`
    fn calculate_flow_from_internal_p(
        &self,
        wind_direction: Orientation360,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        p_z_ref: f64,
        f_cross: bool,
        shield_class: VentilationShieldClass,
        r_v_arg: f64,
    ) -> anyhow::Result<(f64, f64)> {
        // Wind pressure coefficient for the air flow path
        let pressure_coefficient_path = get_pressure_coefficient_from_pitch_and_orientation(
            f_cross,
            shield_class,
            self.z,
            wind_direction,
            self.orientation,
            self.pitch,
        )?;

        let c_vent_path = self.calculate_flow_coeff_for_vent(r_v_arg);
        // Calculate airflow through each vent
        let air_flow = self.calculate_ventilation_through_vents_using_internal_p(
            u_site,
            t_e,
            t_z,
            c_vent_path,
            pressure_coefficient_path,
            p_z_ref,
        );

        // Sum airflows entering and leaving - based on Equation 60 and 61
        let mut qv_in_through_vent = 0.;
        let mut qv_out_through_vent = 0.;

        if air_flow >= 0. {
            qv_in_through_vent += air_flow
        } else {
            qv_out_through_vent += air_flow
        }

        // Convert volume air flow rate to mass air flow rate
        Ok(convert_to_mass_air_flow_rate(
            qv_in_through_vent,
            qv_out_through_vent,
            t_e,
            t_z,
            self.p_a_alt,
        ))
    }
}

// NOTE - In the python implementation this is a property of Leaks
// low exponent through leaks based on value in B.3.3.14
const N_LEAK: f64 = 0.667;

/// An object to represent Leaks
#[derive(Debug, Clone)]
struct Leaks {
    h_path: f64,
    delta_p_leak_ref: f64,
    a_roof: f64,
    a_facades: f64,
    a_leak: f64,
    qv_delta_p_leak_ref: f64,
    facade_direction: FacadeDirection,
    _altitude: f64,
    p_a_alt: f64,
    z: f64,
    // In Python there is an extra property:
    // n_leak - this is now N_LEAK as it is constant
    c_leak_path: f64,
}

impl Leaks {
    /// Arguments:
    /// * `midheight` - mid-height of the air flow path relative to ventilation zone floor level
    /// * `delta_p_leak_ref` - Reference pressure difference (From pressure test e.g. blower door = 50Pa)
    /// * `qv_delta_p_leak_ref` - flow rate through
    /// * `facade_direction` - The direction of the facade the leak is on.
    /// * `area_roof` - Surface area of the roof of the ventilation zone (m2)
    /// * `area_facades` - Surface area of facades (m2)
    /// * `area_leak` - Reference area of the envelope airtightness index qv_delta_p_leak_ref (depends on national context)
    /// * `altitude` - altitude of dwelling above sea level (m)
    /// * `ventilation_zone_base_height` - Base height of the ventilation zone relative to ground (m)
    ///
    /// Based on Section 6.4.3.6 Airflow through leaks from BS EN 16798-7.
    //
    fn new(
        midheight: f64,
        delta_p_leak_ref: f64,
        qv_delta_p_leak_ref: f64,
        facade_direction: FacadeDirection,
        area_roof: f64,
        area_facades: f64,
        area_leak: f64,
        altitude: f64,
        ventilation_zone_base_height: f64,
    ) -> Self {
        let mut leak = Self {
            h_path: midheight,
            delta_p_leak_ref,
            a_roof: area_roof,
            a_facades: area_facades,
            a_leak: area_leak,
            qv_delta_p_leak_ref,
            facade_direction,
            _altitude: altitude,
            p_a_alt: adjust_air_density_for_altitude(altitude),
            z: midheight + ventilation_zone_base_height,
            c_leak_path: Default::default(),
        };
        leak.c_leak_path = leak.calculate_flow_coeff_for_leak();
        leak
    }

    fn calculate_flow_coeff_for_leak(&self) -> f64 {
        // Leakage coefficient of roof, estimated to be proportional to ratio
        // of surface area of the facades to that of the facades plus the roof.
        fn is_wind_segment(facade_direction: FacadeDirection) -> bool {
            matches!(
                facade_direction,
                FacadeDirection::WindSeg1
                    | FacadeDirection::WindSeg2
                    | FacadeDirection::WindSeg3
                    | FacadeDirection::WindSeg4
                    | FacadeDirection::WindSeg5
            )
        }

        //  c_leak - Leakage coefficient of ventilation zone
        let c_leak = self.qv_delta_p_leak_ref * self.a_leak / (self.delta_p_leak_ref).powf(N_LEAK);

        if !is_wind_segment(self.facade_direction) {
            // leak in roof
            let c_leak_roof = c_leak * self.a_roof / (self.a_facades + self.a_roof);
            return c_leak_roof; // Table B.12
        }

        // Leakage coefficient of facades, estimated to be proportional to ratio
        // of surface area of the roof to that of the facades plus the roof.
        let c_leak_facades = c_leak * self.a_facades / (self.a_facades + self.a_roof);
        0.25 * c_leak_facades // Table B.12
    }

    /// Calculate the airflow through leaks from internal pressure
    /// Arguments:
    ///      u_site -- wind velocity at zone level (m/s)
    ///      t_e -- external air temperature (K)
    ///      t_z -- thermal zone air temperature (K)
    ///      c_p_path -- wind pressure coefficient at the height of the window part
    ///      p_z_ref -- internal reference pressure (Pa)
    fn calculate_ventilation_through_leaks_using_internal_p(
        &self,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        c_p_path: f64,
        p_z_ref: f64,
    ) -> f64 {
        // For each couple of height and wind pressure coefficient associated with vents,
        // the air flow rate.
        let delta_p_path = calculate_pressure_difference_at_an_airflow_path(
            self.h_path,
            c_p_path,
            u_site,
            t_e,
            t_z,
            p_z_ref,
        );

        self.c_leak_path * f64::from(sign(delta_p_path)) * delta_p_path.abs().powf(N_LEAK)
    }

    fn calculate_flow_from_internal_p(
        &self,
        u_site: f64,
        t_e: f64,
        t_z: f64,
        p_z_ref: f64,
        f_cross: bool,
        shield_class: VentilationShieldClass,
    ) -> anyhow::Result<(f64, f64)> {
        // Wind pressure coefficient for the air flow path
        let pressure_coefficient_path =
            get_pressure_coefficient(f_cross, shield_class, self.z, self.facade_direction)?; // #TABLE from annex B

        // Calculate airflow through each leak
        let mut qv_in_through_leak = 0.;
        let mut qv_out_through_leak = 0.;
        let air_flow = self.calculate_ventilation_through_leaks_using_internal_p(
            u_site,
            t_e,
            t_z,
            pressure_coefficient_path,
            p_z_ref,
        );

        // Add airflow entering and leaving through leak
        if air_flow >= 0. {
            qv_in_through_leak += air_flow;
        } else {
            qv_out_through_leak += air_flow;
        }

        // Convert volume air flow rate to mass air flow rate
        let (qm_in_through_leak, qm_out_through_leak) = convert_to_mass_air_flow_rate(
            qv_in_through_leak,
            qv_out_through_leak,
            t_e,
            t_z,
            self.p_a_alt,
        );

        Ok((qm_in_through_leak, qm_out_through_leak))
    }
}

/// An object to represent AirTerminalDevices
#[derive(Clone, Copy, Debug)]
pub(crate) struct AirTerminalDevices {
    c_d_atd: f64,
    n_atd: f64,
    a_atd: f64,
    delta_p_atd_ref: f64,
    // NOTE - in Python we have c_atd_path as an instance variable but here we calculate it when needed instead
}
// TODO (from Python) uncomment when re-implementing ATDs
// // remove following directive when things start referencing AirTerminalDevices (upstream is not fully implemented as of 0.30)
// #[allow(dead_code)]
// impl AirTerminalDevices {
//     /// Construct a AirTerminalDevices object
//     /// Arguments:
//     /// a_atd -- equivalent area of the air terminal device (m2)
//     /// delta_p_atd_ref -- Reference pressure difference for an air terminal device (Pa)
//     /// Method: Based on Section 6.4.3.2.2 from BS EN 16798-7
//     fn new(a_atd: f64, delta_p_atd_ref: f64) -> Self {
//         Self {
//             c_d_atd: 0.6, // Discharge coefficient for air terminal devices based on B.3.2.1
//             n_atd: 0.5,   // Flow exponent of air terminal devices based on B.3.2.2
//             a_atd,
//             delta_p_atd_ref,
//         }
//     }
//
//     /// The airflow coefficient of the ATD is calculated
//     /// from the equivalent area A_vent value, according to
//     /// EN 13141-1 and EN 13141-2.
//     /// Equation 26 from BS EN 16798-7.
//     fn calculate_flow_coeff_for_atd(&self) -> f64 {
//         // NOTE: The standard does not define what the below 3600 and 10000 are.
//         (3600. / 10000.)
//             * self.c_d_atd
//             * self.a_atd
//             * (2. / p_a_ref()).powf(0.5)
//             * (1. / self.delta_p_atd_ref).powf(self.n_atd - 0.5)
//     }
//
//     /// The pressure loss at internal air terminal devices is calculated from
//     /// the total air flow rate passing through the device.
//     /// Equation 25 from BS EN 16798-7.
//     /// Solving for qv_pdu.
//     /// Arguments:
//     /// qv_pdu - volume flow rate through passive and hybrid ducts.
//     fn calculate_pressure_difference_atd(&self, qv_pdu: f64) -> f64 {
//         let c_atd_path = self.calculate_flow_coeff_for_atd();
//
//         -(f64::from(sign(qv_pdu))) * (qv_pdu.abs() / c_atd_path).powf(1. / self.n_atd)
//     }
// }
//
// /// An object to represent Cowls
// // remove following directive when something references Cowls type
// #[allow(dead_code)]
// struct Cowls {
//     c_p_cowl_roof: f64,
//     height: f64,
//     // NOTE - in Python we have delta_cowl_height as an instance variable but here we calculate it when needed from the height
// }
//
// // remove following directive when something references Cowls type
// #[allow(dead_code)]
// impl Cowls {
//     /// Construct a Cowls object
//     /// Arguments:
//     /// height - height Between the top of the roof and the roof outlet in m (m)
//     fn new(height: f64) -> Self {
//         Self {
//             c_p_cowl_roof: 0., // Default B.3.3.5
//             height,
//         }
//     }
//
//     /// Interpreted Table B.9 from BS EN 16798-7
//     /// Get values for delta_C_cowl_height.
//     /// Arguments:
//     /// height - height Between the top of the roof and the roof outlet in m (m)
//     fn get_delta_cowl_height(&self) -> f64 {
//         if self.height < 0.5 {
//             -0.0
//         } else if (0.5..=1.).contains(&self.height) {
//             -0.1
//         } else {
//             0.2
//         }
//     }
// }

/// An object to represent CombustionAppliances
#[derive(Clone, Copy, Debug)]
pub(crate) struct CombustionAppliances {
    f_as: f64,
    f_ff: f64,
}

impl CombustionAppliances {
    /// Construct a CombustionAppliances object
    /// Arguments:
    /// f_op_comp -- Operation requirement signal (combustion appliance) (0 =  OFF ; 1 = ON)
    /// supply_situation - Combustion air supply situation: 'room_air' or 'outside'
    /// exhaust_situation - flue gas exhaust situation: 'into_room', 'into_separate_duct' or 'into_mech_vent'
    /// f_ff -- combustion air flow factor
    /// p_h_fi - Combustion appliance heating fuel input power (kW)
    #[allow(dead_code)]
    pub(crate) fn new(
        supply_situation: CombustionAirSupplySituation,
        exhaust_situation: FlueGasExhaustSituation,
        fuel_type: CombustionFuelType,
        appliance_type: CombustionApplianceType,
    ) -> Self {
        Self {
            f_as: get_appliance_system_factor(supply_situation, exhaust_situation), // Combustion appliance system factor (0 or 1)
            f_ff: get_fuel_flow_factor(fuel_type, appliance_type), // Fuel flow factor (0-5)
        }
    }

    /// Calculate additional air flow rate required for the operation of
    /// combustion appliance q_v_comb.
    /// Arguments:
    ///     f_op_comp --  Operation requirement signal (combustion appliance) (0 =  OFF ; 1 = ON)
    ///     p_h_fi -- Combustion appliance heating fuel input power (kW)
    /// Returns:
    ///     q_v_in_through_comb, q_v_out_through_comb
    fn calculate_air_flow_req_for_comb_appliance(&self, f_op_comp: f64, p_h_fi: f64) -> (f64, f64) {
        // TODO (from the Python) flue is considered as vertical passive duct, standard formulas in CIBSE guide.
        let q_v_in_through_comb = 0.; // (37)
        let mut q_v_out_through_comb = 0.; // (38)

        if f_op_comp == 1. {
            let q_v_comb = 3.6 * f_op_comp * self.f_as * self.f_ff * p_h_fi; // (35)
            q_v_out_through_comb = -q_v_comb; // temp associated with q_v_out_through_comb is ventilation zone temperature tz
        }

        (q_v_in_through_comb, q_v_out_through_comb)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct StoppedFanLeakage {
    coefficients: StoppedFanLeakageCoefficients,
    p_a_alt: f64,
}

impl StoppedFanLeakage {
    pub fn new(
        back_draught_protection: BackDraughtProtection,
        diameter: ExtractFanDiameter,
        altitude: f64,
    ) -> anyhow::Result<Self> {
        let coefficients = *STOPPED_FAN_LEAKAGE_COEFFICIENTS.get(&(back_draught_protection, diameter))
            .expect("No stopped-fan coefficients for extract fan diameter and back draught protection input combination. This combination was expected to have been caught as invalid.");

        Ok(Self {
            coefficients,
            p_a_alt: adjust_air_density_for_altitude(altitude),
        })
    }

    /// Calculate the air flow rate through the fan while it is stopped (m3/h)
    ///
    ///        Arguments:
    ///        * `delta_p_path` - pressure difference across the fan (Pa), positive when outside
    ///                       pressure is the higher and so drives air inward
    ///        * `fraction_stopped` - fraction of the time step for which the fan is stopped (0-1)
    ///
    ///        Returns:
    ///            Air flow rate through the stopped fan (m3/h), positive inward and negative
    ///            outward, averaged over the whole time step.
    fn calculate_volume_flow_rate(&self, delta_p_path: f64, fraction_stopped: f64) -> f64 {
        let (flow_coeff, flow_exponent) = if delta_p_path >= 0. {
            let StoppedFanLeakageCoefficients {
                flow_coeff_inward: flow_coeff,
                flow_exponent_inward: flow_exponent,
                ..
            } = self.coefficients;
            (flow_coeff, flow_exponent)
        } else {
            let StoppedFanLeakageCoefficients {
                flow_coeff_outward: flow_coeff,
                flow_exponent_outward: flow_exponent,
                ..
            } = self.coefficients;
            (flow_coeff, flow_exponent)
        };

        // Above the fitted range the outward flow is continued at the turbulent
        // exponent rather than the fitted one, anchored at the flow the fit gives at
        // the limit so that it stays continuous there and still rises with pressure.
        // Fitting over a narrow band leaves the exponents poorly constrained, and an
        // outward exponent above 1 grows faster than any passive opening can. Inward
        // flow keeps its fitted exponent, which the measurements put below the
        // turbulent value throughout, so it needs no bound.
        let delta_p_magnitude = delta_p_path.abs();
        let flow_rate_l_per_s =
            if delta_p_path < 0.0 && delta_p_magnitude > STOPPED_FAN_FIT_PRESSURE_MAX {
                flow_coeff
                    * STOPPED_FAN_FIT_PRESSURE_MAX.powf(flow_exponent)
                    * (delta_p_magnitude / STOPPED_FAN_FIT_PRESSURE_MAX)
                        .powf(STOPPED_FAN_FLOW_EXPONENT_TURBULENT)
            } else {
                flow_coeff * delta_p_magnitude.powf(flow_exponent)
            };

        flow_rate_l_per_s.copysign(delta_p_path) * fraction_stopped / LITRES_PER_CUBIC_METRE as f64
            * SECONDS_PER_HOUR as f64
    }

    /// Calculate the air mass flow rates in and out through the stopped fan
    ///
    ///        Arguments:
    ///        * `delta_p_path` - pressure difference across the fan (Pa), positive when outside
    ///                        pressure is the higher and so drives air inward
    ///        * `fraction_stopped` - fraction of the time step for which the fan is stopped (0-1)
    ///        * `t_e` - external air temperature (K)
    ///        * `t_z` - thermal zone air temperature (K)
    fn calculate_flow_from_internal_p(
        &self,
        delta_p_path: f64,
        fraction_stopped: f64,
        t_e: f64,
        t_z: f64,
    ) -> (f64, f64) {
        let air_flow = self.calculate_volume_flow_rate(delta_p_path, fraction_stopped);

        let mut qv_in_through_stopped_fan = 0.0;
        let mut qv_out_through_stopped_fan = 0.0;
        if air_flow >= 0. {
            qv_in_through_stopped_fan = air_flow;
        } else {
            qv_out_through_stopped_fan = air_flow;
        }

        convert_to_mass_air_flow_rate(
            qv_in_through_stopped_fan,
            qv_out_through_stopped_fan,
            t_e,
            t_z,
            self.p_a_alt,
        )
    }
}

/// An object to represent Mechanical Ventilation
#[derive(Debug)]
pub(crate) struct MechanicalVentilation {
    // theta_z_t will be referenced once upstream reference is implementable
    _theta_z_t: f64,
    sup_air_flw_ctrl: SupplyAirFlowRateControlType,
    _sup_air_temp_ctrl: SupplyAirTemperatureControlType,
    _q_h_des: f64,
    _q_c_des: f64,
    _theta_ctrl_sys: Option<f64>,
    vent_data: MechVentData,
    _total_volume: f64,
    ctrl_intermittent_mev: Option<Arc<SetpointTimeControl>>,
    sfp: f64,
    energy_supply_conn: EnergySupplyConnection,
    _altitude: f64,
    pub(crate) design_outdoor_air_flow_rate_m3_h: f64,
    mvhr_eff: f64,
    mvhr_location: Option<MVHRLocation>,
    mvhr_ductwork: Vec<Ductwork>,
    z_intake: Option<f64>,
    z_exhaust: Option<f64>,
    qv_oda_req_design: f64,
    p_a_alt: f64,
    stopped_fan_leakage: Option<StoppedFanLeakage>,
}

// From table B.4, for residential buildings, default f_ctrl = 1
const MECHANICAL_VENTILATION_F_CTRL: f64 = 1.;

// f_sys (BS EN 16798-7:2017 clause 6.4.3.2.1 / table B.5) is defined only as a
// "factor accounting for the uncertainty in the delivered air flow rate"; the
// standard does not specify what that uncertainty represents. As it cannot be
// distinguished from the in-use uncertainty already applied to the specific fan
// power, it is set to 1.0 (rather than table B.5's certified, f_ctrl=1 value of
// 1.1) to avoid double-counting.
const MECHANICAL_VENTILATION_F_SYS: f64 = 1.0;
// Section B.3.3.7 defaults E_v = 1 (this is the assumption for perfect mixing)
const MECHANICAL_VENTILATION_E_V: f64 = 1.;

impl MechanicalVentilation {
    /// Construct a Mechanical Ventilation object
    /// Arguments:
    /// sup_air_flw_ctrl -- supply air flow rate control
    /// sup_air_temp_ctrl --supply air temperature control
    /// q_h_des -- design zone heating need to be covered by the mechanical ventilation system
    /// q_c_des -- design zone cooling need to be covered by the mechanical ventilation system
    /// vent_type -- ventilation system type
    /// specific_fan_power -- in W / (litre / second), assumed inclusive of any in use factors if sfp_in_use_factor not supplied
    /// design_outdoor_air_flow_rate -- design outdoor air flow rate in m3/h
    /// simulation_time -- reference to Simulation time object
    /// energy_supply_conn -- Energy supply connection
    /// total_volume  -- Total zone volume (m3)
    /// altitude -- altitude of dwelling above sea level (m)
    /// orientation_exhaust -- orientation of the exhaust (degrees) - for MVHR/MEV
    /// pitch_exhaust -- pitch of the exhaust (degrees) - for MVHR/MEV
    /// midheight_exhaust -- mid height of exhaust air flow path relative to ventilation zone (m) - for MVHR/MEV
    /// ventilation_zone_base_height -- Base height of the ventilation zone relative to ground (m)
    /// ctrl_intermittent_MEV -- reference to Control object with boolean schedule
    /// defining when the MechVent should be on.
    /// mvhr_eff -- MVHR efficiency
    /// theta_ctrl_sys -- Temperature variation based on control system (K)
    /// orientation_intake -- orientation of the intake (degrees) - for MVHR
    /// pitch_intake -- pitch of the intake (degrees) - for MVHR
    /// h_path_intake -- mid height of intake air flow path relative to ventilation zone (m) - for MVHR
    /// sfp_in_use_factor -- in-use factor to be applied to specific_fan_power. default of 1 if not supplied
    pub(crate) fn new(
        _sup_air_flw_ctrl: SupplyAirFlowRateControlType,
        _sup_air_temp_ctrl: SupplyAirTemperatureControlType,
        q_h_des: f64,
        q_c_des: f64,
        vent_data: MechVentData,
        specific_fan_power: f64,
        design_outdoor_air_flow_rate: f64,
        energy_supply_conn: EnergySupplyConnection,
        total_volume: f64,
        altitude: f64,
        ventilation_zone_base_height: f64,
        ctrl_intermittent_mev: Option<Arc<SetpointTimeControl>>,
        mvhr_eff: Option<f64>,
        theta_ctrl_sys: Option<f64>, // Only required if sup_air_temp_ctrl = LOAD_COM
        sfp_in_use_factor: f64,
        mvhr_location: Option<MVHRLocation>,
        mvhr_ductwork: Option<Vec<Ductwork>>,
        ventilation_zone_height: Option<f64>,
        stopped_fan_leakage: Option<StoppedFanLeakage>,
    ) -> anyhow::Result<Self> {
        let (z_intake, z_exhaust) = match vent_data {
            MechVentData::Mvhr {
                h_path_intake,
                h_path_exhaust,
                ..
            } => (
                // There is some validation in the python that suggests h_path may not exist but also earlier validation to ensure it does!
                (h_path_intake + ventilation_zone_base_height).into(),
                (h_path_exhaust + ventilation_zone_base_height).into(),
            ),

            MechVentData::PositiveInputVentilation { .. } => {
                if let Some(ventilation_zone_height) = ventilation_zone_height {
                    (
                        (ventilation_zone_height + ventilation_zone_base_height).into(),
                        None,
                    )
                } else {
                    bail!("ventilation_zone_height is None for PositiveInputVentilation");
                }
            }

            MechVentData::CentralisedContinuousMev { h_path_exhaust, .. }
            | MechVentData::DecentralisedContinuousMev { h_path_exhaust, .. }
            | MechVentData::IntermittentMev { h_path_exhaust, .. } => {
                (None, (h_path_exhaust + ventilation_zone_base_height).into())
            }
        };

        Ok(Self {
            _theta_z_t: 0., // TODO (from Python) get Thermal zone temperature - used for LOAD
            sup_air_flw_ctrl: SupplyAirFlowRateControlType::Oda, // TODO (from Python) currently hard coded until load comp implemented
            _sup_air_temp_ctrl: SupplyAirTemperatureControlType::NoControl, // TODO (from Python) currently hard coded until load comp implemented
            _q_h_des: q_h_des,
            _q_c_des: q_c_des,
            _theta_ctrl_sys: theta_ctrl_sys,
            vent_data,
            _total_volume: total_volume,
            ctrl_intermittent_mev,
            sfp: specific_fan_power * sfp_in_use_factor,
            energy_supply_conn,
            _altitude: altitude,
            design_outdoor_air_flow_rate_m3_h: design_outdoor_air_flow_rate, // in m3/h
            mvhr_eff: mvhr_eff.unwrap_or(0.0),
            mvhr_location,
            mvhr_ductwork: mvhr_ductwork.unwrap_or_default(),
            z_intake,
            z_exhaust,
            // Calculated variables
            qv_oda_req_design: Self::calculate_required_outdoor_air_flow_rate_from_parameters(
                MECHANICAL_VENTILATION_F_CTRL,
                MECHANICAL_VENTILATION_F_SYS,
                MECHANICAL_VENTILATION_E_V,
                design_outdoor_air_flow_rate,
            ),
            p_a_alt: adjust_air_density_for_altitude(altitude),
            stopped_fan_leakage,
        })
    }

    /// Calculate required outdoor ventilation air flow rates.
    /// Equation 9 from BS EN 16798-7.
    fn calculate_required_outdoor_air_flow_rate_from_parameters(
        f_ctrl: f64,
        f_sys: f64,
        e_v: f64,
        design_outdoor_air_flow_rate_m3_h: f64,
    ) -> f64 {
        // Required outdoor air flow rate in m3/h
        ((f_ctrl * f_sys) / e_v) * design_outdoor_air_flow_rate_m3_h
    }

    fn calculate_required_outdoor_flow_rate(&self) -> f64 {
        Self::calculate_required_outdoor_air_flow_rate_from_parameters(
            MECHANICAL_VENTILATION_F_CTRL,
            MECHANICAL_VENTILATION_F_SYS,
            MECHANICAL_VENTILATION_E_V,
            self.design_outdoor_air_flow_rate_m3_h,
        )
    }

    /// Calculate required outdoor air flow rates at the air terminal devices
    /// Equations 10-17 from BS EN 16798-7
    /// Adjusted to be based on ventilation type instead of vent_sys_op.
    fn calc_req_oda_flow_rates_at_atds(&self) -> anyhow::Result<(f64, f64)> {
        let (qv_sup_req, qv_eta_req) = if self.vent_type().is_balanced() {
            // NOTE: Calculation of effective flow rate of external air (in func
            // calc_mech_vent_air_flw_rates_req_to_supply_vent_zone) assumes that
            // supply and extract are perfectly balanced (as defined above), so
            // any future change to this assumption will need to be considered
            // with that in mind
            (self.qv_oda_req_design, -self.qv_oda_req_design)
        } else if self.vent_type().is_extract_only() {
            (0., -self.qv_oda_req_design)
        } else if self.vent_type().is_supply_only() {
            (self.qv_oda_req_design, 0.)
        } else {
            bail!("Unrecognised ventilation system type")
        };

        Ok((qv_sup_req, qv_eta_req))
    }

    /// Returns the fraction of the timestep for which the ventilation is running
    fn f_op_v(&self, timestep: Timestep) -> anyhow::Result<f64> {
        if self.vent_type().is_intermittent() {
            let f_op_v = self
                .ctrl_intermittent_mev
                .as_ref()
                .and_then(|ctrl| ctrl.setpnt(timestep));
            match f_op_v {
                Some(f_op_v) if (0. ..=1.).contains(&f_op_v) => Ok(f_op_v),
                _ => bail!("Error f_op_v is not between 0 and 1"),
            }
        } else if self.vent_type().is_continuous() {
            Ok(1.)
        } else {
            // NOTE - this will happen for VentType::Piv
            // same behaviour as Python
            bail!("Unknown mechanical ventilation system type")
        }
    }

    /// Calculate the pressure difference across the extract point of the system (Pa)
    ///
    ///        Arguments:
    ///        * `u_site` - wind velocity at zone level (m/s)
    ///        * `wind_direction` - direction wind is blowing from, in clockwise degrees from North
    ///        * `f_cross` - boolean, dependent on if cross ventilation is possible or not
    ///        * `shield_class` - indicates exposure to wind
    ///        * `t_z` - thermal zone temperature (K)
    ///        * `t_e` - external air temperature (K)
    ///        * `p_z_ref` - internal reference pressure (Pa)
    fn pressure_difference_exhaust(
        &self,
        u_site: f64,
        wind_direction: Orientation360,
        f_cross: bool,
        shield_class: VentilationShieldClass,
        t_z: f64,
        t_e: f64,
        p_z_ref: f64,
    ) -> anyhow::Result<f64> {
        let panic_message = "pressure_difference_exhaust only expected to be called for MVHR, Intermittent MEV, Centralised Continuous MEV, or Decentralised Continuous MEV";

        let (orientation_exhaust, pitch_exhaust, h_path_exhaust) = match &self.vent_data {
            MechVentData::IntermittentMev {
                orientation_exhaust,
                pitch_exhaust,
                h_path_exhaust,
                ..
            }
            | MechVentData::CentralisedContinuousMev {
                orientation_exhaust,
                pitch_exhaust,
                h_path_exhaust,
                ..
            }
            | MechVentData::DecentralisedContinuousMev {
                orientation_exhaust,
                pitch_exhaust,
                h_path_exhaust,
                ..
            }
            | MechVentData::Mvhr {
                orientation_exhaust,
                pitch_exhaust,
                h_path_exhaust,
                ..
            } => (*orientation_exhaust, *pitch_exhaust, *h_path_exhaust),
            _ => unreachable!("{}", panic_message),
        };
        let z_exhaust = *self.z_exhaust.as_ref().expect(panic_message);

        let pressure_coefficient_exhaust = get_pressure_coefficient_from_pitch_and_orientation(
            f_cross,
            shield_class,
            z_exhaust,
            wind_direction,
            orientation_exhaust,
            pitch_exhaust,
        )?;

        Ok(calculate_pressure_difference_at_an_airflow_path(
            h_path_exhaust,
            pressure_coefficient_exhaust,
            u_site,
            t_e,
            t_z,
            p_z_ref,
        ))
    }

    /// Calculate the air mass flow rates in and out through the fan while stopped
    ///
    /// Returns zero in both directions unless leakage through the stopped fan has been
    /// described for this system.
    ///
    /// Arguments:
    ///        * `u_site` - wind velocity at zone level (m/s)
    ///        * `wind_direction` - direction wind is blowing from, in clockwise degrees from North
    ///        * `f_cross` - boolean, dependent on if cross ventilation is possible or not
    ///        * `shield_class` - indicates exposure to wind
    ///        * `t_z` - thermal zone temperature (K)
    ///        * `t_e` - external air temperature (K)
    ///        * `p_z_ref`- internal reference pressure (Pa)
    fn air_flow_rates_through_stopped_fan(
        &self,
        u_site: f64,
        wind_direction: Orientation360,
        f_cross: bool,
        shield_class: VentilationShieldClass,
        t_z: f64,
        t_e: f64,
        p_z_ref: f64,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64)> {
        let stopped_fan_leakage = if let Some(stopped_fan_leakage) = self.stopped_fan_leakage {
            stopped_fan_leakage
        } else {
            return Ok((0.0, 0.0));
        };

        let delta_p_exhaust = self.pressure_difference_exhaust(
            u_site,
            wind_direction,
            f_cross,
            shield_class,
            t_z,
            t_e,
            p_z_ref,
        )?;

        Ok(stopped_fan_leakage.calculate_flow_from_internal_p(
            delta_p_exhaust,
            1.0 - self.f_op_v(timestep)?,
            t_e,
            t_z,
        ))
    }

    /// Calculate the air flow rates to and from the ventilation zone required from mechanical ventilation.
    ///
    /// * `u_site` - wind velocity at zone level (m/s)
    /// * `wind_direction` - direction wind is blowing from, in clockwise degrees from North
    /// * `f_cross` - boolean, dependent on if cross ventilation is possible or not
    /// * `shield_class` - indicates exposure to wind
    /// * `t_z` - thermal zone temperature (K)
    /// * `t_e` - external air temperature (K)
    /// * `p_z_ref` - internal reference pressure (Pa)
    fn calc_mech_vent_air_flw_rates_req_to_supply_vent_zone(
        &self,
        u_site: f64,
        wind_direction: Orientation360,
        f_cross: bool,
        shield_class: VentilationShieldClass,
        t_z: f64,
        t_e: f64,
        p_z_ref: f64,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64, f64)> {
        // Required air flow at air terminal devices
        let (qv_sup_req, qv_eta_req) = self.calc_req_oda_flow_rates_at_atds()?;

        // Calculate pressure differences based on system type
        let (delta_p_intake, delta_p_exhaust) = if self.vent_type().has_supply() {
            let (orientation_intake, pitch_intake, h_path_intake) = match self.vent_data {
                MechVentData::Mvhr {
                    orientation_intake,
                    pitch_intake,
                    h_path_intake,
                    ..
                } => (orientation_intake, pitch_intake, h_path_intake),
                MechVentData::PositiveInputVentilation {
                    orientation_intake,
                    pitch_intake,
                    h_path_intake,
                    ..
                } => (orientation_intake, pitch_intake, h_path_intake),
                _ => unreachable!(
                    "Vent type has supply so is expected to be MVHR or Positive Input Ventilation"
                ),
            };
            let pressure_coefficient_intake = get_pressure_coefficient_from_pitch_and_orientation(
                f_cross,
                shield_class,
                self.z_intake.expect("z_intake was expected to be set"),
                wind_direction,
                orientation_intake,
                pitch_intake,
            )?;
            let delta_p_intake = calculate_pressure_difference_at_an_airflow_path(
                h_path_intake,
                pressure_coefficient_intake,
                u_site,
                t_e,
                t_z,
                p_z_ref,
            );

            (delta_p_intake, 0.)
        } else if self.vent_type().has_extract() {
            let delta_p_exhaust = self.pressure_difference_exhaust(
                u_site,
                wind_direction,
                f_cross,
                shield_class,
                t_z,
                t_e,
                p_z_ref,
            )?;

            (0., delta_p_exhaust)
        } else {
            bail!("Unrecognised ventilation system type");
        };

        // Amount of air flow depends on controls
        let (qv_sup_dis_req, qv_eta_dis_req) = match self.sup_air_flw_ctrl {
            SupplyAirFlowRateControlType::Oda => {
                let f_op_v = self.f_op_v(timestep)?;
                let flow_change_coefficient = self.vent_type().flow_change_coefficients();

                // Based on Equation 18 and 19
                let mut qv_sup_dis_req = f_op_v * qv_sup_req;
                if self.vent_type().has_supply() {
                    // Back pressure changes the flow the fan delivers while it runs, so the
                    // change applies for the same part of the time step as the flow it acts on
                    let flow_intake_change_due_to_pressure =
                        f_op_v * flow_change_coefficient * delta_p_intake
                            / LITRES_PER_CUBIC_METRE as f64
                            * SECONDS_PER_HOUR as f64;
                    qv_sup_dis_req =
                        max_of_2(0., qv_sup_dis_req + flow_intake_change_due_to_pressure);
                }

                let mut qv_eta_dis_req = f_op_v * qv_eta_req;
                if self.vent_type().has_extract() {
                    // Back pressure changes the flow the fan delivers while it runs, so the
                    // change applies for the same part of the time step as the flow it acts on
                    let flow_exhaust_change_due_to_pressure =
                        f_op_v * flow_change_coefficient * delta_p_exhaust
                            / LITRES_PER_CUBIC_METRE as f64
                            * SECONDS_PER_HOUR as f64;
                    qv_eta_dis_req =
                        min_of_2(0., qv_eta_dis_req + flow_exhaust_change_due_to_pressure);
                }

                (qv_sup_dis_req, qv_eta_dis_req)
            }
        };

        // Calculate effective flow rate of external air
        // NOTE: Technically, the MVHR system supplies air at a higher
        // temperature than the outside air. However, it is simpler to
        // account for the heat recovery effect using an "equivalent" or
        // "effective" flow rate of external air
        let qv_effective_heat_recovery_saving = qv_sup_dis_req * self.mvhr_eff;

        // Convert volume air flow rate to mass air flow rate
        let (qm_sup_dis_req, qm_eta_dis_req) =
            convert_to_mass_air_flow_rate(qv_sup_dis_req, qv_eta_dis_req, t_e, t_z, self.p_a_alt);

        let qm_in_effective_heat_recovery_saving = convert_volume_flow_rate_to_mass_flow_rate(
            qv_effective_heat_recovery_saving,
            t_e,
            self.p_a_alt,
        );

        Ok((
            qm_sup_dis_req,
            qm_eta_dis_req,
            qm_in_effective_heat_recovery_saving,
        ))
    }

    /// Calculate gains and energy use due to fans
    /// zone_volume -- volume of the zone (m3)
    /// total_volume -- volume of the dwelling (m3)
    /// vent_type -- one of "Intermittent MEV", "Centralised continuous MEV",
    /// "Decentralised continuous MEV", "MVHR" or "POSITIVE_INPUT_VENTILATION".
    pub(crate) fn fans(
        &self,
        zone_volume: f64,
        total_volume: f64,
        throughput_factor: Option<f64>,
        timestep: Timestep,
    ) -> anyhow::Result<f64> {
        let _throughput_factor = throughput_factor.unwrap_or(1.0);
        // Calculate energy use by fans
        let fan_power_w = (self.sfp
            * (self.qv_oda_req_design / f64::from(SECONDS_PER_HOUR))
            * f64::from(LITRES_PER_CUBIC_METRE))
            * (zone_volume / total_volume);
        let fan_energy_use_kwh = (fan_power_w / f64::from(WATTS_PER_KILOWATT))
            * timestep.step
            * self.f_op_v(timestep)?;

        let (supply_fan_energy_use_kwh, extract_fan_energy_use_in_kwh) = match self.vent_type() {
            MechVentType::IntermittentMev
            | MechVentType::CentralisedContinuousMev
            | MechVentType::DecentralisedContinuousMev => {
                // Fan energy use = 0
                (0.0, fan_energy_use_kwh)
            }
            MechVentType::Mvhr => {
                // Balanced, therefore split power between extract and supply fans
                (fan_energy_use_kwh / 2., fan_energy_use_kwh / 2.)
            }
            MechVentType::PositiveInputVentilation => (fan_energy_use_kwh, 0.0),
        };
        self.energy_supply_conn
            .demand_energy(supply_fan_energy_use_kwh, timestep.index)?;
        self.energy_supply_conn
            .demand_energy(extract_fan_energy_use_in_kwh, timestep.index)?;

        Ok(supply_fan_energy_use_kwh * f64::from(WATTS_PER_KILOWATT) / timestep.step)
    }

    /// Calculate the internal gains/losses from MVHR ductwork.
    ///
    /// Accounts for the cascade effect where losses in extract/intake ducts
    /// affect the temperatures in supply/exhaust ducts after the heat exchanger.
    ///
    /// Arguments:
    /// * `temp_intake` - outdoor air temperature entering the system, in degrees C
    /// * `temp_extract` - indoor air temperature being extracted, in degrees C
    ///
    /// Returns:
    ///   Internal gains in Watts (positive = heat gained by dwelling,
    ///                            negative = heat lost from dwelling)
    fn calc_internal_gains_ductwork(&self, temp_intake: f64, temp_extract: f64) -> f64 {
        let mut gains_internal_intake_duct = 0.0;
        let mut gains_internal_supply_duct = 0.0;
        let mut gains_internal_extract_duct = 0.0;
        let mut gains_internal_exhaust_duct = 0.0;

        let vol_flow_rate_m3_per_hr = self.calculate_required_outdoor_flow_rate();
        let vol_flow_rate_litres_per_s =
            vol_flow_rate_m3_per_hr * LITRES_PER_CUBIC_METRE as f64 / SECONDS_PER_HOUR as f64;

        match self.mvhr_location {
            // Outside location
            // Air inside the duct loses heat, external environment gains heat
            // Loses energy to outside in extract duct - losses must be X by the efficiency of heat recovery
            // Loses energy to outside in supply duct - lose all because after MVHR unit
            Some(MVHRLocation::Outside) => {
                for duct in self.mvhr_ductwork.iter() {
                    if duct.duct_type() == DuctType::Extract {
                        gains_internal_extract_duct -=
                            duct.duct_heat_loss(temp_extract, temp_intake) * self.mvhr_eff;
                    }
                }

                // Account for effect of losses from extract duct on temperature in supply duct
                let temp_gain_extract_duct = gains_internal_extract_duct
                    / (vol_flow_rate_litres_per_s * AIR.volumetric_heat_capacity());

                // The duct heat loss calculation assumes a uniform temperature in the duct equal to the
                // temperature before any heat gains/losses. If the volume flow rate is low enough, this
                // can cause an unrealistically large temperature difference to be calculated, so the
                // temperature difference needs to be limited.
                let temp_gain_extract_duct = if temp_gain_extract_duct < 0. {
                    // temp_gain_extract_duct is negative, so must be limited by taking max of value and limit
                    temp_gain_extract_duct.max(temp_intake - temp_extract)
                } else {
                    // temp_gain_extract_duct is positive, so must be limited by taking min of value and limit
                    temp_gain_extract_duct.min(temp_intake - temp_extract)
                };

                // Recalculate duct gains to account for limit on temperature change of air flowing through
                gains_internal_extract_duct = temp_gain_extract_duct
                    * vol_flow_rate_litres_per_s
                    * AIR.volumetric_heat_capacity();

                let temp_heat_exch_hot_side = temp_extract + temp_gain_extract_duct;
                let temp_supply_duct =
                    temp_intake + self.mvhr_eff * (temp_heat_exch_hot_side - temp_intake);

                // Process supply ductwork (after heat exchanger)
                for duct in self.mvhr_ductwork.iter() {
                    if duct.duct_type() == DuctType::Supply {
                        // Heat loss from supply ducts is to outside, so subtract from internal gains
                        gains_internal_supply_duct -=
                            duct.duct_heat_loss(temp_supply_duct, temp_intake);
                    }
                }
            }
            // Inside location
            // This will be a negative heat loss i.e. air inside the duct gains heat, dwelling loses heat
            // Gains energy from zone in intake duct - benefit of gain must be X by the efficiency of heat recovery
            // Gains energy from zone in exhaust duct
            Some(MVHRLocation::Inside) => {
                // Process intake ductwork (before heat exchanger)
                for duct in self.mvhr_ductwork.iter() {
                    if duct.duct_type() == DuctType::Intake {
                        // Heat loss from intake ducts is to zone, so add to internal gains (may be negative gains)
                        gains_internal_intake_duct +=
                            duct.duct_heat_loss(temp_intake, temp_extract) * self.mvhr_eff;
                    }
                }

                // Account for effect of heat gained by intake duct on temperature in exhaust duct
                let temp_gain_intake_duct = -gains_internal_intake_duct
                    / (vol_flow_rate_litres_per_s * AIR.volumetric_heat_capacity());

                // The duct heat loss calculation assumes a uniform temperature in the duct equal to the
                // temperature before any heat gains/losses. If the volume flow rate is low enough, this
                // can cause an unrealistically large temperature difference to be calculated, so the
                // temperature difference needs to be limited.
                let temp_gain_intake_duct = if temp_gain_intake_duct < 0. {
                    // temp_gain_intake_duct is negative, so must be limited by taking max of value and limit
                    temp_gain_intake_duct.max(temp_extract - temp_intake)
                } else {
                    // temp_gain_intake_duct is positive, so must be limited by taking min of value and limit
                    temp_gain_intake_duct.min(temp_extract - temp_intake)
                };

                // Recalculate duct gains to account for limit on temperature change of air flowing through
                gains_internal_intake_duct = -temp_gain_intake_duct
                    * vol_flow_rate_litres_per_s
                    * AIR.volumetric_heat_capacity();

                let temp_heat_exch_cld_side = temp_intake + temp_gain_intake_duct;
                let temp_exhaust_duct =
                    temp_extract - self.mvhr_eff * (temp_extract - temp_heat_exch_cld_side);

                // Process exhaust ductwork (after heat exchanger)
                for duct in self.mvhr_ductwork.iter() {
                    if duct.duct_type() == DuctType::Exhaust {
                        gains_internal_exhaust_duct +=
                            duct.duct_heat_loss(temp_exhaust_duct, temp_extract);
                    }
                }
            }
            _ => {
                // not MVHR so no pipework losses
            }
        }

        gains_internal_intake_duct
            + gains_internal_supply_duct
            + gains_internal_extract_duct
            + gains_internal_exhaust_duct
    }

    pub fn vent_type(&self) -> MechVentType {
        self.vent_data.into()
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum MechVentData {
    IntermittentMev {
        orientation_exhaust: Orientation360,
        pitch_exhaust: f64,
        h_path_exhaust: f64,
    },
    CentralisedContinuousMev {
        orientation_exhaust: Orientation360,
        pitch_exhaust: f64,
        h_path_exhaust: f64,
    },
    DecentralisedContinuousMev {
        orientation_exhaust: Orientation360,
        pitch_exhaust: f64,
        h_path_exhaust: f64,
    },
    Mvhr {
        orientation_intake: Orientation360,
        pitch_intake: f64,
        h_path_intake: f64,
        orientation_exhaust: Orientation360,
        pitch_exhaust: f64,
        h_path_exhaust: f64,
    },
    PositiveInputVentilation {
        orientation_intake: Orientation360,
        pitch_intake: f64,
        h_path_intake: f64,
    },
}

impl From<MechVentData> for MechVentType {
    fn from(value: MechVentData) -> Self {
        match value {
            MechVentData::IntermittentMev { .. } => MechVentType::IntermittentMev,
            MechVentData::CentralisedContinuousMev { .. } => MechVentType::CentralisedContinuousMev,
            MechVentData::DecentralisedContinuousMev { .. } => {
                MechVentType::DecentralisedContinuousMev
            }
            MechVentData::Mvhr { .. } => MechVentType::Mvhr,
            MechVentData::PositiveInputVentilation { .. } => MechVentType::PositiveInputVentilation,
        }
    }
}

//         orientation_intake: Orientation360 | None = None,  # For MVHR intake
//         pitch_intake: float | None = None,
//         h_path_intake: float | None = None,
//
//

//         orientation_intake: Orientation360 | None = None,  # For MVHR intake
//         pitch_intake: float | None = None,
//         h_path_intake: float | None = None,

/// A class to represent Infiltration and Ventilation object
#[derive(Debug)]
pub(crate) struct InfiltrationVentilation {
    f_cross: bool,
    shield_class: VentilationShieldClass,
    c_rgh_site: f64,
    ventilation_zone_height: f64,
    windows: Vec<Window>,
    vents: Vec<Vent>,
    leaks: Vec<Leaks>,
    lower_facade_leaks: Vec<Leaks>,
    other_leaks: Vec<Leaks>,
    combustion_appliances: Vec<CombustionAppliances>,
    air_terminal_devices: Vec<AirTerminalDevices>,
    mech_vents: Vec<Arc<MechanicalVentilation>>,
    detailed_output_heating_cooling: bool,
    p_a_alt: f64,
    total_volume: f64,
    smart_air_brick_control: Option<Arc<SetpointTimeControl>>,
    vents_open_during_airtightness_test: Option<bool>,
    smart_air_brick_floor_area_fraction: f64,
    detailed_results: Arc<RwLock<Vec<VentilationDetailedResult>>>,
    #[cfg(test)] // optional behaviour override for tests, akin to mocking
    calc_air_changes_fn: Option<CalcAirChangesFn>,
    infiltration_reduction_lower: f64,
    infiltration_increase_lower: f64,
}

#[cfg(test)]
type CalcAirChangesFn = fn(
    &InfiltrationVentilation,
    f64,
    Orientation360,
    f64,
    f64,
    f64,
    Option<f64>,
    f64,
    Option<ReportingFlag>,
    Timestep,
) -> anyhow::Result<f64>;

/// Arguments:
/// * `f_cross` - cross-ventilation factor
/// * `shield_class` - indicates the exposure to wind of an air flow path on a facade
///                    (can can be open, normal or shielded)
/// * `terrain class`
/// * `average_roof_pitch`
/// * `windows` - list of windows
/// * `vents` - list of vents
/// * `leaks` - required inputs for leaks
/// * `combustion_appliances`
/// * `air_terminal_devices` - list of air terminal devices
/// * `mech_vents` - list of mech vents
/// * `detailed_output_heating_cooling` - whether to output detailed heating/cooling data
/// * `altitude` - altitude of dwelling above sea level (m)
/// * `total_volume` - total zone volume
/// * `ventilation_zone_base_height` -- base height of the ventilation zone (m)
/// * `smart_air_brick_control` - SetpointTimeControl for smart air brick opening ratio
/// * `vents_open_during_airtightness_test` - whether airbricks were open or closed during airtightness test
/// * `smart_air_brick_floor_area_fraction` - proportion of the floor area to which smart air bricks apply
impl InfiltrationVentilation {
    pub(crate) fn new(
        f_cross: bool,
        shield_class: VentilationShieldClass,
        terrain_class: &TerrainClass,
        average_roof_pitch: f64,
        windows: Vec<Window>,
        vents: Vec<Vent>,
        leaks: CompletedVentilationLeaks,
        combustion_appliances: Vec<CombustionAppliances>,
        air_terminal_devices: Vec<AirTerminalDevices>,
        mech_vents: Vec<Arc<MechanicalVentilation>>,
        detailed_output_heating_cooling: bool,
        altitude: f64,
        total_volume: f64,
        ventilation_zone_base_height: f64,
        smart_air_brick_control: Option<Arc<SetpointTimeControl>>,
        vents_open_during_airtightness_test: Option<bool>,
        smart_air_brick_floor_area_fraction: Option<f64>,
    ) -> anyhow::Result<Self> {
        let ventilation_zone_height = leaks.ventilation_zone_height;
        let all_leaks = Self::make_leak_objects(
            leaks,
            average_roof_pitch,
            ventilation_zone_base_height,
            f_cross,
        );
        // Separate lower facade leaks (indices 0-1, at 0.25×zone height) from
        // other leaks (upper facade + roof). Smart air brick adjustment applies
        // only to the lower facade where the air bricks are located.
        let lower_facade_leaks = all_leaks.as_slice()[0..2].to_vec();
        let other_leaks = all_leaks.as_slice()[2..].to_vec();
        let smart_air_brick_floor_area_fraction =
            smart_air_brick_floor_area_fraction.unwrap_or(1.0);
        //  Precompute the infiltration adjustment factors for lower facade leaks.
        //  The BRE Airex ECO4 trial (2024) found an 11.3% reduction in overall
        //  dwelling airtightness when vents close. Since this reduction is
        //  physically attributable to the lower facade leaks (where the air
        //  bricks are), we scale the factor so that adjusting only those leaks
        //  produces the target overall reduction.
        //
        //  Lower facade leaks (2 of 4 facade leaks) contribute:
        //    fraction_lower = 0.5 * A_facades / (A_facades + A_roof)
        //  of total leakage coefficient. The reduction applied to lower facade
        //  leaks is therefore: target / fraction_lower.
        //
        //  The raw trial value (0.113) is calibrated upward to 0.139 so that
        //  the representative case (semi-detached, test_result=12, U=0.8,
        //  R=0.7) achieves a ~6.6% space heat demand reduction, matching the
        //  target in the methodology paper.
        //
        // The airtightness test measures the dwelling in whichever vent state
        // it was carried out in, so that state is the baseline the adjustment
        // works from. Closing the vents from the open state takes a fraction R
        // of whole-dwelling leakage away, a multiplier of (1 - R). Opening them
        // from the closed state puts the same leakage back, a multiplier of
        // 1 / (1 - R), which is 1 + R / (1 - R). At whole-dwelling level the two
        // multipliers are reciprocals of each other.
        //
        // Only the lower facade leaks are adjusted, so R and R / (1 - R) are
        // each divided by the lower facade share to give the factor applied to
        // those leaks. Dividing by the share does not preserve the reciprocal
        // relationship, so each factor is derived from its own whole-dwelling
        // figure. The share is geometric, a fixed proportion of the measured
        // total, and so is the same whichever state the test was carried out in.
        let area_facades = leaks.area_facades;
        let area_roof = leaks.area_roof;
        let area_total = area_facades + area_roof;
        let infiltration_reduction_overall = 0.139 * smart_air_brick_floor_area_fraction;
        let infiltration_increase_overall =
            infiltration_reduction_overall / (1.0 - infiltration_reduction_overall);

        let (infiltration_reduction_lower, infiltration_increase_lower) = if smart_air_brick_control
            .is_some()
        {
            if area_total > 0.0 && area_facades > 0.0 {
                let fraction_lower_facade = 0.5 * area_facades / area_total;

                let (infiltration_reduction_lower, infiltration_increase_lower) = (
                    infiltration_reduction_overall / fraction_lower_facade,
                    infiltration_increase_overall * fraction_lower_facade,
                );

                if vents_open_during_airtightness_test == Some(true)
                    && infiltration_reduction_lower >= 1.0
                {
                    bail!("Smart air brick infiltration reduction cannot be represented: closing the vents removes {infiltration_reduction_overall:.3} of whole-dwelling leakage, but the lower facade carries only {fraction_lower_facade:.3} of it. Raise area_facades ({area_facades} m²) relative to area_roof ({area_roof} m²).");
                }

                (infiltration_reduction_lower, infiltration_increase_lower)
            } else {
                (0.0, 0.0)
            }
        } else {
            (0.0, 0.0)
        };

        Ok(Self {
            f_cross,
            shield_class,
            c_rgh_site: terrain_class_to_roughness_coeff(
                terrain_class,
                ventilation_zone_base_height + ventilation_zone_height / 2.,
            ),
            ventilation_zone_height,
            windows,
            vents,
            leaks: all_leaks,
            lower_facade_leaks,
            other_leaks,
            combustion_appliances,
            air_terminal_devices,
            mech_vents,
            detailed_output_heating_cooling,
            p_a_alt: adjust_air_density_for_altitude(altitude),
            total_volume,
            detailed_results: Default::default(),
            #[cfg(test)]
            calc_air_changes_fn: None,
            smart_air_brick_control,
            vents_open_during_airtightness_test,
            smart_air_brick_floor_area_fraction,
            infiltration_reduction_lower,
            infiltration_increase_lower,
        })
    }

    #[cfg(test)] // set override of ach function under test scenario
    fn set_calc_air_changes_fn(&mut self, calc_air_changes_fn: CalcAirChangesFn) {
        self.calc_air_changes_fn.replace(calc_air_changes_fn);
    }

    pub(crate) fn mech_vents(&self) -> &Vec<Arc<MechanicalVentilation>> {
        &self.mech_vents
    }

    /// Calculate total volume air flow rate entering ventilation zone
    /// Equation 68 from BS EN 16798-7
    #[cfg(test)]
    fn calculate_total_volume_air_flow_rate_in(qm_in: f64, external_air_density: f64) -> f64 {
        qm_in / external_air_density // from weather file?
    }

    /// Calculate total volume air flow rate leaving ventilation zone
    /// Equation 69 from BS EN 16798-7
    #[cfg(test)]
    fn calculate_total_volume_air_flow_rate_out(qm_out: f64, zone_air_density: f64) -> f64 {
        qm_out / zone_air_density
    }

    /// Distribute leaks around the dwelling according to Table B.12 from BS EN 16798-7.
    /// Create 5 leak objects:
    ///     At 0.25*Height of the Ventilation Zone in the Windward facade
    ///     At 0.25*Height of the Ventilation Zone in the Leeward facade
    ///     At 0.75*Height of the Ventilation Zone in the Windward facade
    ///     At 0.75*Height of the Ventilation Zone in the Leeward facade
    ///     At the Height of the Ventilation Zone in the roof
    /// Arguments:
    /// leak - dict of leaks input data from JSON file
    /// average_roof_pitch - calculated in project.py, average pitch of all roof elements weighted by area (degrees)
    fn make_leak_objects(
        leaks: CompletedVentilationLeaks,
        average_roof_pitch: f64,
        ventilation_zone_base_height: f64,
        f_cross: bool,
    ) -> Vec<Leaks> {
        let h_path1_2 = 0.25 * leaks.ventilation_zone_height;
        let h_path3_4 = 0.75 * leaks.ventilation_zone_height;
        let h_path5 = leaks.ventilation_zone_height;
        let h_path_list = [h_path1_2, h_path1_2, h_path3_4, h_path3_4, h_path5];

        let roof_pitch = if f_cross {
            match average_roof_pitch {
                ..10.0 => FacadeDirection::Roof10,
                10.0..=30.0 => FacadeDirection::Roof10_30,
                30.0..60.0 => FacadeDirection::Roof30,
                _ => panic!("Average roof pitch was not expected to be greater than 60 degrees."),
            }
        } else {
            FacadeDirection::Roof
        };

        // interim approach until implementation of new envelope leakage method
        // assign windward to wind segment 2, Leeward to wind segment 4
        // facade_direction = ["Windward", "Leeward", "Windward", "Leeward", roof_pitch]
        let facade_direction = [
            FacadeDirection::WindSeg2,
            FacadeDirection::WindSeg4,
            FacadeDirection::WindSeg2,
            FacadeDirection::WindSeg4,
            roof_pitch,
        ];

        (0..5)
            .map(|i| {
                Leaks::new(
                    h_path_list[i],
                    leaks.test_pressure,
                    leaks.test_result,
                    facade_direction[i],
                    leaks.area_roof,
                    leaks.area_facades,
                    leaks.env_area,
                    leaks.altitude,
                    ventilation_zone_base_height,
                )
            })
            .collect()
    }

    // // TODO (from Python) uncomment when re-implementing ATDs
    // /// Implicit solver for qv_pdu
    // fn calculate_qv_pdu(
    //     &self,
    //     qv_pdu: f64,
    //     p_z_ref: f64,
    //     t_z: f64,
    //     t_e: f64,
    //     h_z: f64,
    // ) -> anyhow::Result<f64> {
    //     let func = |qv_pdu, [p_z_ref, t_z, h_z]: [f64; 3]| {
    //         Ok(self.implicit_formula_for_qv_pdu(qv_pdu, p_z_ref, t_z, t_e, h_z))
    //     };
    //
    //     fsolve(func, qv_pdu, [p_z_ref, t_z, h_z]) // returns qv_pdu
    // }
    //
    // /// Implicit formula solving for qv_pdu as unknown.
    // /// Equation 30 from BS EN 16798-7
    // /// Arguments:
    // /// qv_pdu -- volume flow rate from passive and hybrid ducts (m3/h)
    // /// p_z_ref -- internal reference pressure (Pa)
    // /// T_z -- thermal zone temperature (K)
    // /// h_z -- height of ventilation zone (m)
    // fn implicit_formula_for_qv_pdu(
    //     &self,
    //     qv_pdu: f64,
    //     p_z_ref: f64,
    //     t_z: f64,
    //     t_e: f64,
    //     h_z: f64,
    // ) -> f64 {
    //     let external_air_density = air_density_at_temp(t_e, self.p_a_alt);
    //     let zone_air_density = air_density_at_temp(t_z, self.p_a_alt);
    //
    //     // TODO (from Python) Standard isn't clear if delta_p_ATD can be totalled or not.
    //     let delta_p_atd_list: Vec<f64> = self
    //         .air_terminal_devices
    //         .iter()
    //         .map(|atd| atd.calculate_pressure_difference_atd(qv_pdu))
    //         .collect();
    //
    //     let delta_p_atd: f64 = delta_p_atd_list.iter().sum();
    //
    //     // Stack effect in passive and hybrid duct. As there is no air transfer
    //     // between levels of the ventilation zone Equation B.1 is used.
    //     let h_pdu_stack = h_z + 2.;
    //
    //     // TODO (from Python) include delta_p_dpu and delta_p_cowl in the return.
    //     delta_p_atd - p_z_ref - h_pdu_stack * G * (external_air_density - zone_air_density)
    // }

    /// The root scalar function will iterate until it finds a value of p_z_ref
    /// that satisfies the mass balance equation.
    /// The root scalar solver allows a range of intervals to be entered.
    /// The loop begins with a small interval to start with and if no solution is
    /// found or the boundary is too small for to cause a sign change then a wider
    /// interval is used until a solution is found.
    pub(crate) fn calculate_internal_reference_pressure(
        &self,
        initial_p_z_ref_guess: f64,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        r_v_arg: f64,
        r_w_arg: Option<f64>,
        simtime: Timestep,
    ) -> Result<f64, InternalReferencePressureCalculationError> {
        let mut last_error: Option<Cow<'static, str>> = None;

        for interval_expansion in INTERVAL_EXPANSION_LIST {
            let bracket = (
                initial_p_z_ref_guess - interval_expansion,
                initial_p_z_ref_guess + interval_expansion,
            );

            let result = root_scalar_for_implicit_mass_balance(
                self,
                wind_speed,
                wind_direction,
                temp_interior_air,
                temp_exterior_air,
                r_v_arg,
                r_w_arg,
                simtime,
                bracket,
            );

            match result {
                Ok(root) => {
                    let p_z_ref = root;
                    return Ok(p_z_ref);
                }
                Err(e) => {
                    last_error.replace(e);
                }
            }
        }

        Err(InternalReferencePressureCalculationError {
            initial_p_z_ref_guess,
            temp_interior_air,
            r_w_arg,
            reported_error: last_error
                .unwrap_or("No solution found over interval expansion".into()),
        })
    }

    /// Used in calculate_internal_reference_pressure function for p_z_ref solve
    pub(crate) fn implicit_mass_balance_for_internal_reference_pressure(
        &self,
        p_z_ref: f64,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        r_v_arg: f64,
        r_w_arg_min_max: Option<f64>,
        flag: Option<ReportingFlag>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let (qm_in, qm_out, _) = self
            .implicit_mass_balance_for_internal_reference_pressure_components(
                p_z_ref,
                wind_speed,
                wind_direction,
                temp_interior_air,
                temp_exterior_air,
                r_v_arg,
                r_w_arg_min_max,
                flag,
                simtime,
            )?;
        Ok(qm_in + qm_out)
    }

    /// Calculate incoming air flow, in m3/hr, at specified conditions
    pub(crate) fn incoming_air_flow(
        &self,
        p_z_ref: f64,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        r_v_arg: f64,
        r_w_arg_min_max: Option<f64>,
        reporting_flag: Option<ReportingFlag>,
        report_effective_flow_rate: Option<bool>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let report_effective_flow_rate = report_effective_flow_rate.unwrap_or(false);
        let (mut qm_in, _, qm_effective_flow_rate) = self
            .implicit_mass_balance_for_internal_reference_pressure_components(
                p_z_ref,
                wind_speed,
                wind_direction,
                temp_interior_air,
                temp_exterior_air,
                r_v_arg,
                r_w_arg_min_max,
                reporting_flag,
                simtime,
            )?;

        if report_effective_flow_rate {
            qm_in -= qm_effective_flow_rate
        }
        Ok(convert_mass_flow_rate_to_volume_flow_rate(
            qm_in,
            celsius_to_kelvin(temp_exterior_air)?,
            self.p_a_alt,
        ))
    }

    /// Calculate the infiltration adjustment for lower facade leaks.
    ///
    /// Returns a multiplier to apply to lower facade leak flows inside
    /// the mass balance solver, so that the solver finds the correct
    /// internal reference pressure accounting for the modified leakage.
    ///
    /// The adjustment is applied only to lower facade leaks (closest to
    /// where the air bricks are physically located) rather than to all leaks.
    /// The reduction and increase factors are scaled so that the overall
    /// dwelling-wide effect matches the target from the BRE Airex ECO4 trial,
    /// whichever vent state the airtightness test was carried out in.
    ///
    /// The subfloor void ventilation component of the floor U-value is
    /// adjusted separately in building_element.py (equiv_therma_trans).
    ///
    /// Returns:
    ///     1.0 = no adjustment (baseline matching airtightness test)
    ///     < 1.0 = reduced infiltration (vents more closed than during test)
    ///     > 1.0 = increased infiltration (vents more open than during test)
    fn calculate_lower_facade_infiltration_adjustment(&self, simtime: Timestep) -> f64 {
        match (
            self.smart_air_brick_control.as_ref(),
            self.vents_open_during_airtightness_test,
        ) {
            (Some(smart_air_brick_control), Some(vents_open_during_airtightness_test)) => {
                let Some(current_opening_ratio) = smart_air_brick_control.setpnt(simtime) else {
                    return 1.0;
                };

                if vents_open_during_airtightness_test {
                    // Vents were OPEN during test.
                    // Closing vents reduces lower facade leakage.
                    1.0 - (self.infiltration_reduction_lower * (1.0 - current_opening_ratio))
                } else {
                    // Vents were CLOSED during test.
                    // Opening vents increases lower facade leakage.
                    1.0 + self.infiltration_increase_lower * current_opening_ratio
                }
            }
            _ => 1.0,
        }
    }

    /// Implicit mass balance for calculation of the internal reference pressure
    /// Equation 67 from BS EN 16798-7.
    ///
    /// Arguments:
    /// * `p_z_ref` - internal reference pressure (Pa)
    /// * `wind_speed` - wind speed, in m/s
    /// * `wind_direction` - direction wind is blowing from, in clockwise degrees from North
    /// * `temp_interior_air` - temperature of air in the zone (C)
    /// * `temp_exterior_air` - temperature of external air (C)
    /// * `reporting_flag` - flag used to give more detailed ventilation outputs (None = no additional reporting)
    ///
    /// Key Variables:
    /// qm_SUP_to_vent_zone - Supply air mass flow rate going to ventilation zone
    /// qm_ETA_from_vent_zone - Extract air mass flow rate from a ventilation zone
    /// qm_in_through_comb - Air mass flow rate entering through combustion appliances
    /// qm_out_through_comb - Air mass flow rate leaving through combustion appliances
    /// qm_in_through_passive_hybrid_ducts - Air mass flow rate entering through passive or hybrid duct
    /// qm_out_through_passive_hybrid_ducts - Air mass flow rate leaving through passive or hybrid duct
    /// qm_in_through_window_opening - Air mass flow rate entering through window opening
    /// qm_out_through_window_opening - Air mass flow rate leaving through window opening
    /// qm_in_through_vents - Air mass flow rate entering through vents (openings in the external envelope)
    /// qm_out_through_vents - Air mass flow rate leaving through vents (openings in the external envelope)
    /// qm_in_through_leaks - Air mass flow rate entering through envelope leakage
    /// qm_out_through_leaks - Air mass flow rate leaving through envelope leakage
    /// qm_in_through_stopped_fans - Air mass flow rate entering through stopped fans
    /// qm_out_through_stopped_fans - Air mass flow rate leaving through stopped fans
    fn implicit_mass_balance_for_internal_reference_pressure_components(
        &self,
        p_z_ref: f64,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        r_v_arg: f64,
        r_w_arg_min_max: Option<f64>,
        reporting_flag: Option<ReportingFlag>,
        timestep: Timestep,
    ) -> anyhow::Result<(f64, f64, f64)> {
        let u_site = wind_speed_at_zone_level(self.c_rgh_site, wind_speed, None, None, None);
        let t_e = celsius_to_kelvin(temp_exterior_air)?;
        let t_z = celsius_to_kelvin(temp_interior_air)?;
        let mut qm_in_through_window_opening = 0.;
        let mut qm_out_through_window_opening = 0.;
        let mut qm_in_through_vents = 0.;
        let mut qm_out_through_vents = 0.;
        let mut qm_in_through_leaks = 0.;
        let mut qm_out_through_leaks = 0.;
        let mut qm_in_through_stopped_fans = 0.;
        let mut qm_out_through_stopped_fans = 0.;
        let mut qm_in_through_comb = 0.;
        let mut qm_out_through_comb = 0.;
        let qm_in_through_passive_hybrid_ducts = 0.;
        let qm_out_through_passive_hybrid_ducts = 0.;
        let mut qm_sup_to_vent_zone = 0.;
        let mut qm_eta_from_vent_zone = 0.;
        let mut qm_in_effective_heat_recovery_saving_total = 0.0;

        for window in &self.windows {
            let (qm_in, qm_out) = window.calculate_flow_from_internal_p(
                wind_direction,
                u_site,
                t_e,
                t_z,
                p_z_ref,
                self.f_cross,
                self.shield_class,
                r_w_arg_min_max,
                timestep,
            )?;
            qm_in_through_window_opening += qm_in;
            qm_out_through_window_opening += qm_out;
        }

        for vent in &self.vents {
            let (qm_in, qm_out) = vent.calculate_flow_from_internal_p(
                wind_direction,
                u_site,
                t_e,
                t_z,
                p_z_ref,
                self.f_cross,
                self.shield_class,
                r_v_arg,
            )?;
            qm_in_through_vents += qm_in;
            qm_out_through_vents += qm_out;
        }

        let lower_facade_adjustment = self.calculate_lower_facade_infiltration_adjustment(timestep);

        for leak in &self.lower_facade_leaks {
            let (qm_in, qm_out) = leak.calculate_flow_from_internal_p(
                u_site,
                t_e,
                t_z,
                p_z_ref,
                self.f_cross,
                self.shield_class,
            )?;
            qm_in_through_leaks += qm_in * lower_facade_adjustment;
            qm_out_through_leaks += qm_out * lower_facade_adjustment;
        }

        for leak in &self.other_leaks {
            let (qm_in, qm_out) = leak.calculate_flow_from_internal_p(
                u_site,
                t_e,
                t_z,
                p_z_ref,
                self.f_cross,
                self.shield_class,
            )?;
            qm_in_through_leaks += qm_in;
            qm_out_through_leaks += qm_out;
        }

        // TODO (from Python) uncomment when re-implementing ATDs
        // for _atd in &self.air_terminal_devices {
        //     let qv_pdu_initial = 0.; // TODO (from Python) get from prev timestep
        //     let h_z = self.ventilation_zone_height;
        //     let qv_pdu = self.calculate_qv_pdu(qv_pdu_initial, p_z_ref, t_z, t_e, h_z)?;
        //
        //     let (qv_pdu_in, qv_pdu_out) = if qv_pdu >= 0. {
        //         (qv_pdu, 0.)
        //     } else {
        //         (0., qv_pdu)
        //     };
        //
        //     let (qm_in_through_phds, qm_out_through_phds) =
        //         convert_to_mass_air_flow_rate(qv_pdu_in, qv_pdu_out, t_e, t_z, self.p_a_alt);
        //
        //     qm_in_through_passive_hybrid_ducts += qm_in_through_phds;
        //     qm_out_through_passive_hybrid_ducts += qm_out_through_phds;
        // }

        for combustion_appliance in &self.combustion_appliances {
            let p_h_fi = 0.; // TODO (from Python) to work out from previous zone temperature? - Combustion appliance heating fuel input power
            let f_op_comb = 1.; // TODO (from Python) work out what turns the appliance on or off. Schedule or Logic?
            let (qv_in, qv_out) =
                combustion_appliance.calculate_air_flow_req_for_comb_appliance(f_op_comb, p_h_fi);
            let (qm_in_comb, qm_out_comb) =
                convert_to_mass_air_flow_rate(qv_in, qv_out, t_e, t_z, self.p_a_alt);
            qm_in_through_comb += qm_in_comb;
            qm_out_through_comb += qm_out_comb;
        }

        for mech_vent in &self.mech_vents {
            let (qm_sup, qm_eta, qm_in_effective_heat_recovery_saving) = mech_vent
                .calc_mech_vent_air_flw_rates_req_to_supply_vent_zone(
                    u_site,
                    wind_direction,
                    self.f_cross,
                    self.shield_class,
                    t_z,
                    t_e,
                    p_z_ref,
                    timestep,
                )?;
            qm_sup_to_vent_zone += qm_sup;
            qm_eta_from_vent_zone += qm_eta;
            qm_in_effective_heat_recovery_saving_total += qm_in_effective_heat_recovery_saving;

            // Air passing through the fan while it is stopped is an unintended opening in
            // the envelope rather than air the fan moves, so it joins the mass balance
            // alongside the envelope leakage but is accumulated separately: the leaks are
            // derived from a measured airtightness result and this flow is calculated, so
            // mixing them would leave neither open to checking. Counting both does not
            // double count, as an airtightness test seals the extract fans and their
            // leakage is absent from the measured figure. Zero unless described for this
            // system.
            let (qm_in, qm_out) = mech_vent.air_flow_rates_through_stopped_fan(
                u_site,
                wind_direction,
                self.f_cross,
                self.shield_class,
                t_z,
                t_e,
                p_z_ref,
                timestep,
            )?;
            qm_in_through_stopped_fans += qm_in;
            qm_out_through_stopped_fans += qm_out;
        }

        let qm_in = qm_in_through_window_opening
            + qm_in_through_vents
            + qm_in_through_leaks
            + qm_in_through_stopped_fans
            + qm_in_through_comb
            + qm_in_through_passive_hybrid_ducts
            + qm_sup_to_vent_zone;

        let qm_out = qm_out_through_window_opening
            + qm_out_through_vents
            + qm_out_through_leaks
            + qm_out_through_stopped_fans
            + qm_out_through_comb
            + qm_out_through_passive_hybrid_ducts
            + qm_eta_from_vent_zone;

        // Output detailed ventilation file
        if self.detailed_output_heating_cooling {
            if let Some(reporting_flag) = reporting_flag {
                let incoming_air_flow =
                    convert_mass_flow_rate_to_volume_flow_rate(qm_in, t_e, self.p_a_alt);
                let air_changes_per_hour = incoming_air_flow / self.total_volume;

                self.detailed_results
                    .write()
                    .push(VentilationDetailedResult {
                        timestep_index: timestep.index,
                        reporting_flag,
                        r_v_arg,
                        incoming_air_flow,
                        total_volume: self.total_volume,
                        air_changes_per_hour,
                        temp_interior_air,
                        p_z_ref,
                        qm_in_through_window_opening,
                        qm_out_through_window_opening,
                        qm_in_through_vents,
                        qm_out_through_vents,
                        qm_in_through_leaks,
                        qm_out_through_leaks,
                        qm_in_through_stopped_fans,
                        qm_out_through_stopped_fans,
                        qm_in_through_comb,
                        qm_out_through_comb,
                        qm_in_through_passive_hybrid_ducts,
                        qm_out_through_passive_hybrid_ducts,
                        qm_sup_to_vent_zone,
                        qm_eta_from_vent_zone,
                        qm_in_effective_heat_recovery_saving_total,
                        qm_in,
                        qm_out,
                    });
            }
        }

        Ok((qm_in, qm_out, qm_in_effective_heat_recovery_saving_total))
    }

    pub(crate) fn output_vent_results(&self) -> Arc<RwLock<Vec<VentilationDetailedResult>>> {
        Arc::clone(&self.detailed_results)
    }

    pub(crate) fn calc_air_changes_per_hour(
        &self,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        r_v_arg: f64,
        r_w_arg: Option<f64>,
        initial_p_z_ref_guess: f64,
        reporting_flag: Option<ReportingFlag>,
        report_effective_flow_rate: Option<bool>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let report_effective_flow_rate = report_effective_flow_rate.unwrap_or(false);
        #[cfg(test)]
        {
            // if there is an override implementation for calculating air changes per hour, use that
            if let Some(calc_ach_fn) = self.calc_air_changes_fn {
                return calc_ach_fn(
                    self,
                    wind_speed,
                    wind_direction,
                    temp_interior_air,
                    temp_exterior_air,
                    r_v_arg,
                    r_w_arg,
                    initial_p_z_ref_guess,
                    reporting_flag,
                    simtime,
                );
            }
        }

        let internal_reference_pressure = self.calculate_internal_reference_pressure(
            initial_p_z_ref_guess,
            wind_speed,
            wind_direction,
            temp_interior_air,
            temp_exterior_air,
            r_v_arg,
            r_w_arg,
            simtime,
        )?;

        let incoming_air_flow = self.incoming_air_flow(
            internal_reference_pressure,
            wind_speed,
            wind_direction,
            temp_interior_air,
            temp_exterior_air,
            r_v_arg,
            r_w_arg,
            reporting_flag,
            report_effective_flow_rate.into(),
            simtime,
        )?;

        Ok(incoming_air_flow / self.total_volume)
    }

    /// Calculates the difference between the target air changes per hour (ACH) and the current ACH.
    ///
    /// Arguments:
    /// * `r_v_arg` - Current vent position, where 0 means vents are fully closed and 1 means vents are fully open.
    /// * `wind_speed` - Speed of the wind.
    /// * `wind_direction` - Direction of the wind.
    /// * `temp_interior_air` - Interior air temperature.
    /// * `temp_exterior_air` - Exterior air temperature.
    /// * `ach_target` - The desired target ACH value that needs to be achieved.
    /// * `r_w_arg` - Parameter related to the wind or building ventilation.
    /// * `initial_p_z_ref_guess` -Initial guess for reference pressure.
    /// * `reporting_flag` - Flag indicating whether to report detailed output
    ///
    /// Returns:
    ///     The adjusted absolute difference between the calculated ACH and the target ACH.
    ///         The difference is rounded to the 10th decimal place and a small gradient adjustment is applied
    ///         to help avoid numerical issues and local minima.
    fn calc_diff_ach_target(
        &self,
        r_v_arg: f64,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        ach_target: f64,
        r_w_arg: Option<f64>,
        initial_p_z_ref_guess: f64,
        reporting_flag: Option<ReportingFlag>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let ach = self.calc_air_changes_per_hour(
            wind_speed,
            wind_direction,
            temp_interior_air,
            temp_exterior_air,
            r_v_arg,
            r_w_arg,
            initial_p_z_ref_guess,
            reporting_flag,
            None,
            simtime,
        )?;

        // To avoid the solver finding local minimums & numerically stagnating:
        // 1. The residuals of this function (ach- ach_target) are rounded to the 10th decimal place
        // 2. A very small gradient (1e-10 * R_v_arg) is added to the residuals to slightly 'tilt'
        //    the surface of the function towards higher R_v_arg values. This is because it can be flat
        //    at low R_v_arg values when flow is dominated by other components.
        Ok(((ach - ach_target) * 1e10).round() / 1e10 - 1e-10 * r_v_arg)
    }

    /// Determines the optimal vent position (R_v_arg) to achieve a desired air
    /// changes per hour (ACH) within specified bounds.
    ///
    /// Arguments:
    /// * `ach_min` - Minimum ACH limit.
    /// * `ach_max` - Maximum ACH limit.
    /// * `initial_r_v_arg` - Initial vent position, 0 = vents closed and 1 = vents fully open.
    /// * `wind_speed` - Speed of the wind.
    /// * `wind_direction` - Direction of the wind.
    /// * `temp_interior_air` - Interior air temperature.
    /// * `temp_exterior_air` - Exterior air temperature.
    /// * `r_w_arg` - Parameter related to the wind or building ventilation.
    /// * `initial_p_z_ref_guess` - Initial guess for reference pressure.
    /// * `reporting_flag` - Flag indicating whether to report detailed output.
    /// * `simtime`
    ///
    /// Returns:
    ///     The optimal vent position (R_v_arg) that brings the ACH within the specified bounds.
    pub(crate) fn find_r_v_arg_within_bounds(
        &self,
        ach_min: Option<f64>,
        ach_max: Option<f64>,
        initial_r_v_arg: f64,
        wind_speed: f64,
        wind_direction: Orientation360,
        temp_interior_air: f64,
        temp_exterior_air: f64,
        r_w_arg: Option<f64>,
        initial_p_z_ref_guess: f64,
        reporting_flag: Option<ReportingFlag>,
        simtime: Timestep,
    ) -> anyhow::Result<f64> {
        let initial_ach = self.calc_air_changes_per_hour(
            wind_speed,
            wind_direction,
            temp_interior_air,
            temp_exterior_air,
            initial_r_v_arg,
            r_w_arg,
            initial_p_z_ref_guess,
            reporting_flag,
            None,
            simtime,
        )?;

        // Determine if initial_ach is within the bounds
        if let (Some(ach_min), Some(ach_max)) = (ach_min, ach_max) {
            if ach_min > ach_max {
                bail!("ach_min must be less than ach_max");
            }
            if ach_min <= initial_ach && initial_ach <= ach_max {
                return Ok(initial_r_v_arg);
            }
        }

        let mut ach_target: Option<f64> = None;
        // Check extremes with fully open or closed vents
        match ach_min {
            Some(ach_min) if initial_ach < ach_min => {
                // If initial ACH is less than ach_min, check ach with vents fully open
                let ach_vent_open = self.calc_air_changes_per_hour(
                    wind_speed,
                    wind_direction,
                    temp_interior_air,
                    temp_exterior_air,
                    1., // vents fully open
                    r_w_arg,
                    initial_p_z_ref_guess,
                    reporting_flag,
                    None,
                    simtime,
                )?;
                if ach_vent_open < ach_min {
                    // If the maximum achievable ACH with vents fully open is less than ach_min
                    return Ok(1.0);
                }

                // If current ACH is too low but ACH with vents fully open is higher than the threshold, set ach_target to ach_min
                ach_target.replace(ach_min);
            }
            _ => {}
        }

        match ach_max {
            Some(ach_max) if initial_ach > ach_max => {
                let ach_vent_closed = self.calc_air_changes_per_hour(
                    wind_speed,
                    wind_direction,
                    temp_interior_air,
                    temp_exterior_air,
                    0., // vents fully closed
                    r_w_arg,
                    initial_p_z_ref_guess,
                    reporting_flag,
                    None,
                    simtime,
                )?;
                if ach_vent_closed > ach_max {
                    // If the minimum achievable ACH with vents fully closed is less than ach_max
                    return Ok(0.0);
                }

                // If current ACH is too high but ACH with vents fully closed is lower than the threshold, set ach_target to ach_max
                ach_target.replace(ach_max);
            }
            _ => {}
        }

        // if ach_target is still None, no need for further adjustment
        let ach_target = match ach_target {
            Some(ach_target) => ach_target,
            None => return Ok(initial_r_v_arg),
        };

        // With ach_target set to either ach_min or ach_max, run a Brent search (as equivalent of the minimize_scalar solver in Python)
        let cost = FindRVArgProblem {
            infiltration_ventilation: self,
            wind_speed,
            wind_direction,
            temp_interior_air,
            temp_exterior_air,
            ach_target,
            r_w_arg,
            initial_p_z_ref_guess,
            reporting_flag,
            simtime,
        };
        let solver = BrentRoot::new(0., 1., 1e-10);

        let optimization = Executor::new(cost, solver).run()?;

        optimization
            .state()
            .best_param
            .ok_or_else(|| anyhow!("No best param available in solver result"))
    }

    pub(crate) fn calc_internal_gains_ductwork(
        &self,
        temp_outdoor_air: f64,
        temp_indoor_air: f64,
    ) -> f64 {
        self.mech_vents()
            .iter()
            .map(|mech_vent| {
                mech_vent.calc_internal_gains_ductwork(temp_outdoor_air, temp_indoor_air)
            })
            .sum_with_accumulator::<Sum2<_>>()
    }

    /// Equivalent of create_infiltration_ventilation in upstream
    pub(crate) fn create(
        input: &InfiltrationVentilationInput,
        zones: &ZoneDictionary,
        detailed_output_heating_cooling: bool,
        energy_supplies: &IndexMap<ArcStr, Arc<RwLock<EnergySupply>>>,
        controls: &Controls,
        smart_air_brick_control: Option<Arc<SetpointTimeControl>>,
        vents_open_during_airtightness_test: Option<bool>,
        smart_air_brick_floor_area_fraction: Option<f64>,
    ) -> anyhow::Result<Self> {
        let ventilation_zone_base_height = input.ventilation_zone_base_height;
        let ventilation_zone_height = input.leaks.ventilation_zone_height;
        // rather than needing to worry about key clashes between zones as the upstream python does, just collate an iterator over the elements themselves
        let unique_building_elements = zones
            .values()
            .flat_map(|zone| zone.building_elements.values());

        let windows = unique_building_elements
            .map(|building_element| {
                anyhow::Ok(
                    if let BuildingElement::Transparent {
                        control_window_openable: window_openable_control,
                        window_part_list,
                        orientation360,
                        pitch,
                        ..
                    } = building_element
                    {
                        Some({
                            let on_off_ctrl = window_openable_control
                                .as_ref()
                                .and_then(|window_openable_control| {
                                    controls.get_with_string(window_openable_control)
                                })
                                .and_then(|ctrl| {
                                    if let Control::OnOffTime(c) = ctrl {
                                        Some(c)
                                    } else {
                                        None
                                    }
                                });
                            anyhow::Ok(Window::new(
                                window_part_list.clone(),
                                *orientation360,
                                *pitch,
                                input.altitude,
                                on_off_ctrl,
                                ventilation_zone_base_height,
                            ))
                        })
                    } else {
                        None
                    },
                )
            })
            .filter_map(|x| x.ok())
            .flatten()
            .try_collect()?;

        let (pitches, areas): (Vec<f64>, Vec<f64>) = zones
            .values()
            .flat_map(|zone| zone.building_elements.values())
            .flat_map(|building_element| match building_element {
                BuildingElement::Opaque { pitch, area, .. }
                    if pitch_class(*pitch) == HeatFlowDirection::Upwards =>
                {
                    Some((pitch, area))
                }
                _ => None,
            })
            .unzip();
        // Work out the average pitch, weighted by area.
        let area_total = areas.iter().copied().sum_with_accumulator::<Sum2<_>>();
        let average_pitch = if !pitches.is_empty() {
            areas
                .iter()
                .map(|x| x / area_total)
                .zip(pitches.iter())
                .map(|(x, &y)| x * y)
                .sum_with_accumulator::<Sum2<_>>()
        } else {
            0.
        };

        let (surface_area_facades_list, surface_area_roof_list) = zones
            .values()
            .flat_map(|zone| zone.building_elements.values())
            .fold((vec![], vec![]), |(mut facades, mut roofs), item| {
                match pitch_class(item.pitch()) {
                    HeatFlowDirection::Horizontal => match item {
                        BuildingElement::Opaque { area, .. } => {
                            facades.push(*area);
                        }
                        BuildingElement::Transparent { height, width, .. } => {
                            let area = height * width;
                            facades.push(area);
                        }
                        _ => {}
                    },
                    HeatFlowDirection::Upwards => match item {
                        BuildingElement::Opaque { area, .. } => {
                            roofs.push(*area);
                        }
                        BuildingElement::Transparent { height, width, .. } => {
                            let area = height * width;
                            roofs.push(area);
                        }
                        _ => {}
                    },
                    _ => {}
                }

                (facades, roofs)
            });

        let surface_area_facades = surface_area_facades_list
            .iter()
            .copied()
            .sum_with_accumulator::<Sum2<_>>();
        let surface_area_roof = surface_area_roof_list
            .iter()
            .copied()
            .sum_with_accumulator::<Sum2<_>>();

        let total_volume = zones.values().map(|z| z.volume).sum::<f64>();

        let vents = input
            .vents
            .values()
            .map(|vent| {
                Vent::new(
                    vent.mid_height_air_flow_path,
                    vent.area_cm2,
                    vent.pressure_difference_ref,
                    vent.orientation360,
                    vent.pitch,
                    input.altitude,
                    ventilation_zone_base_height,
                )
            })
            .collect();

        let leaks = CompletedVentilationLeaks::complete_input(
            input,
            surface_area_facades,
            surface_area_roof,
        );

        let combustion_appliances = vec![];
        // there is no combustion appliances field defined in the Python input file for 0.36+
        // let combustion_appliances = input
        //     .combustion_appliances
        //     .values()
        //     .map(|combustion_appliances_data| {
        //         CombustionAppliances::new(
        //             combustion_appliances_data.supply_situation,
        //             combustion_appliances_data.exhaust_situation,
        //             combustion_appliances_data.fuel_type,
        //             combustion_appliances_data.appliance_type,
        //         )
        //     })
        //     .collect();

        // (unfinished in upstream Python)
        let atds = Default::default();

        let mut mechanical_ventilations: Vec<Arc<MechanicalVentilation>> = Default::default();

        for (mech_vents_name, mech_vents_data) in input.mechanical_ventilation.iter() {
            // Assign the appropriate control object
            let ctrl_intermittent_mev: Option<Arc<SetpointTimeControl>> = mech_vents_data
                .control
                .as_ref()
                .and_then(|ctrl_name| controls.get_with_string(ctrl_name))
                .iter()
                .filter_map(|ctrl| {
                    if let Control::SetpointTime(control) = ctrl {
                        Some(control.clone())
                    } else {
                        None
                    }
                })
                .next();
            let sfp_in_use_factor = mech_vents_data.sfp_in_use_factor;

            let stopped_fan_leakage: Option<StoppedFanLeakage> =
                if let MechanicalVentilationInput {
                    vent_data:
                        MechVentDataInput::IntermittentMev {
                            leakage_when_stopped:
                                MechanicalVentilationLeakageWhenStopped {
                                    back_draught_protection,
                                    diameter,
                                },
                            ..
                        },
                    ..
                } = &mech_vents_data
                {
                    Some(StoppedFanLeakage::new(
                        *back_draught_protection,
                        *diameter,
                        input.altitude,
                    )?)
                } else {
                    None
                };

            // let leakage_when_stopped_data = mech_vents_data.

            let energy_supply = energy_supplies
                .get(&mech_vents_data.energy_supply)
                .ok_or_else(|| {
                    anyhow!(
                    "The energy supply '{}' indicated for mechanical ventilation was not declared.",
                    mech_vents_data.energy_supply
                )
                })?;
            let energy_supply_connection =
                EnergySupply::connection(energy_supply.clone(), mech_vents_name)?;

            let vent_intake_data = mech_vents_data.vent_data.position_intake();
            let vent_exhaust_data = mech_vents_data.vent_data.position_exhaust();

            let vent_data = match (vent_intake_data, vent_exhaust_data) {
                (
                    Some((orientation_intake, pitch_intake, h_path_intake)),
                    Some((orientation_exhaust, pitch_exhaust, h_path_exhaust)),
                ) => MechVentData::Mvhr {
                    orientation_intake,
                    pitch_intake,
                    h_path_intake,
                    orientation_exhaust,
                    pitch_exhaust,
                    h_path_exhaust,
                },
                (None, Some((orientation_exhaust, pitch_exhaust, h_path_exhaust))) => {
                    match mech_vents_data.vent_data {
                        input::MechVentData::IntermittentMev { .. } => {
                            MechVentData::IntermittentMev {
                                orientation_exhaust,
                                pitch_exhaust,
                                h_path_exhaust,
                            }
                        }
                        input::MechVentData::CentralisedContinuousMev { .. } => {
                            MechVentData::CentralisedContinuousMev {
                                orientation_exhaust,
                                pitch_exhaust,
                                h_path_exhaust,
                            }
                        }
                        input::MechVentData::DecentralisedContinuousMev { .. } => {
                            MechVentData::DecentralisedContinuousMev {
                                orientation_exhaust,
                                pitch_exhaust,
                                h_path_exhaust,
                            }
                        }
                        _ => unreachable!(
                            "Unexpected mechanical ventilation type with only exhaust position"
                        ),
                    }
                }
                (Some((orientation_intake, pitch_intake, h_path_intake)), None) => {
                    MechVentData::PositiveInputVentilation {
                        orientation_intake,
                        pitch_intake,
                        h_path_intake,
                    }
                }
                (None, None) => {
                    unreachable!(
                        "Exhaust position is required for this mechanical ventilation type"
                    );
                }
            };

            let mvhr_ductwork: Option<Vec<Ductwork>> =
                if matches!(mech_vents_data.vent_data, input::MechVentData::Mvhr { .. }) {
                    mech_vents_data
                        .ductwork
                        .iter()
                        .map(|ductwork_data| {
                            let MechanicalVentilationDuctwork {
                                cross_section_shape,
                                duct_perimeter_mm,
                                internal_diameter_mm,
                                external_diameter_mm,
                                ..
                            } = ductwork_data;

                            let (duct_perimeter, internal_diameter, external_diameter): (
                                Option<f64>,
                                Option<f64>,
                                Option<f64>,
                            ) = match ductwork_data.cross_section_shape {
                                DuctShape::Circular => (
                                    None,
                                    internal_diameter_mm
                                        .map(|diameter| diameter / MILLIMETRES_IN_METRE as f64),
                                    external_diameter_mm
                                        .map(|diameter| diameter / MILLIMETRES_IN_METRE as f64),
                                ),
                                DuctShape::Rectangular => (
                                    duct_perimeter_mm
                                        .map(|perimeter| perimeter / MILLIMETRES_IN_METRE as f64),
                                    None,
                                    None,
                                ),
                            };

                            Ductwork::new(
                                cross_section_shape.to_owned(),
                                duct_perimeter,
                                internal_diameter,
                                external_diameter,
                                ductwork_data.length,
                                ductwork_data.insulation_thermal_conductivity,
                                ductwork_data.insulation_thickness_mm / MILLIMETRES_IN_METRE as f64,
                                ductwork_data.reflective,
                                ductwork_data.duct_type,
                            )
                        })
                        .collect::<Result<Vec<_>, _>>()?
                        .into()
                } else {
                    None
                };
            mechanical_ventilations.push(Arc::new(MechanicalVentilation::new(
                mech_vents_data.supply_air_flow_rate_control,
                mech_vents_data.supply_air_temperature_control_type,
                0.,
                0.,
                vent_data,
                mech_vents_data.sfp,
                mech_vents_data.design_outdoor_air_flow_rate,
                energy_supply_connection,
                total_volume,
                input.altitude,
                input.ventilation_zone_base_height,
                ctrl_intermittent_mev,
                match mech_vents_data.vent_data {
                    input::MechVentData::Mvhr { .. } => mech_vents_data.mvhr_efficiency,
                    input::MechVentData::IntermittentMev { .. }
                    | input::MechVentData::CentralisedContinuousMev { .. }
                    | input::MechVentData::DecentralisedContinuousMev { .. }
                    | input::MechVentData::PositiveInputVentilation { .. } => None,
                },
                None,
                sfp_in_use_factor,
                if matches!(mech_vents_data.vent_data, input::MechVentData::Mvhr { .. }) {
                    mech_vents_data.mvhr_location
                } else {
                    None
                },
                if matches!(mech_vents_data.vent_data, input::MechVentData::Mvhr { .. }) {
                    mvhr_ductwork
                } else {
                    None
                },
                Some(ventilation_zone_height),
                stopped_fan_leakage,
            )?));
        }

        InfiltrationVentilation::new(
            input.cross_vent_possible,
            input.shield_class,
            &input.terrain_class,
            average_pitch,
            windows,
            vents,
            leaks,
            combustion_appliances,
            atds,
            mechanical_ventilations,
            detailed_output_heating_cooling,
            input.altitude,
            total_volume,
            ventilation_zone_base_height,
            smart_air_brick_control,
            vents_open_during_airtightness_test,
            smart_air_brick_floor_area_fraction,
        )
    }
}

struct FindRVArgProblem<'a> {
    infiltration_ventilation: &'a InfiltrationVentilation,
    wind_speed: f64,
    wind_direction: Orientation360,
    temp_interior_air: f64,
    temp_exterior_air: f64,
    ach_target: f64,
    r_w_arg: Option<f64>,
    initial_p_z_ref_guess: f64,
    reporting_flag: Option<ReportingFlag>,
    simtime: Timestep,
}

impl CostFunction for FindRVArgProblem<'_> {
    type Param = f64;
    type Output = f64;

    fn cost(&self, param: &Self::Param) -> Result<Self::Output, Error> {
        InfiltrationVentilation::calc_diff_ach_target(
            self.infiltration_ventilation,
            *param,
            self.wind_speed,
            self.wind_direction,
            self.temp_interior_air,
            self.temp_exterior_air,
            self.ach_target,
            self.r_w_arg,
            self.initial_p_z_ref_guess,
            self.reporting_flag,
            self.simtime,
        )
    }
}

struct ImplicitMassBalanceProblem<'a> {
    wind_speed: f64,
    wind_direction: Orientation360,
    temp_interior_air: f64,
    temp_exterior_air: f64,
    r_v_arg: f64,
    r_w_arg: Option<f64>,
    simtime: Timestep,
    infiltration_ventilation: &'a InfiltrationVentilation,
}

impl CostFunction for ImplicitMassBalanceProblem<'_> {
    type Param = f64;
    type Output = f64;

    fn cost(&self, p_z_ref: &Self::Param) -> Result<Self::Output, Error> {
        let cost = self
            .infiltration_ventilation
            .implicit_mass_balance_for_internal_reference_pressure(
                *p_z_ref,
                self.wind_speed,
                self.wind_direction,
                self.temp_interior_air,
                self.temp_exterior_air,
                self.r_v_arg,
                self.r_w_arg,
                None,
                self.simtime,
            )?;
        Ok(cost)
    }
}

fn root_scalar_for_implicit_mass_balance(
    infiltration_ventilation: &InfiltrationVentilation,
    wind_speed: f64,
    wind_direction: Orientation360,
    temp_interior_air: f64,
    temp_exterior_air: f64,
    r_v_arg: f64,
    r_w_arg: Option<f64>,
    simtime: Timestep,
    bracket: (f64, f64),
) -> Result<f64, Cow<'static, str>> {
    let problem = ImplicitMassBalanceProblem {
        wind_speed,
        wind_direction,
        temp_interior_air,
        temp_exterior_air,
        r_v_arg,
        r_w_arg,
        simtime,
        infiltration_ventilation,
    };

    let tol = 0.;

    let (min, max) = bracket;
    let solver = BrentRoot::new(min, max, tol);

    let executor = Executor::new(problem, solver);
    let res = executor.run();

    let best_p_z_ref = match res {
        Ok(res) => res.state().best_param,
        Err(e) => return Err(e.to_string().into()),
    };

    match best_p_z_ref {
        Some(p_z_ref) => Ok(p_z_ref),
        None => Err("No best_param in result".into()),
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct VentilationDetailedResult {
    timestep_index: usize,
    reporting_flag: ReportingFlag,
    r_v_arg: f64,
    incoming_air_flow: f64,
    total_volume: f64,
    air_changes_per_hour: f64,
    temp_interior_air: f64,
    p_z_ref: f64,
    qm_in_through_window_opening: f64,
    qm_out_through_window_opening: f64,
    qm_in_through_vents: f64,
    qm_out_through_vents: f64,
    qm_in_through_leaks: f64,
    qm_out_through_leaks: f64,
    qm_in_through_stopped_fans: f64,
    qm_out_through_stopped_fans: f64,
    qm_in_through_comb: f64,
    qm_out_through_comb: f64,
    qm_in_through_passive_hybrid_ducts: f64,
    qm_out_through_passive_hybrid_ducts: f64,
    qm_sup_to_vent_zone: f64,
    qm_eta_from_vent_zone: f64,
    qm_in_effective_heat_recovery_saving_total: f64,
    qm_in: f64,
    qm_out: f64,
}

impl VentilationDetailedResult {
    pub(crate) fn as_string_values(&self) -> Vec<String> {
        vec![
            self.timestep_index.to_string(),
            self.reporting_flag.to_string(),
            self.r_v_arg.to_string(),
            self.incoming_air_flow.to_string(),
            self.total_volume.to_string(),
            self.air_changes_per_hour.to_string(),
            self.temp_interior_air.to_string(),
            self.p_z_ref.to_string(),
            self.qm_in_through_window_opening.to_string(),
            self.qm_out_through_window_opening.to_string(),
            self.qm_in_through_vents.to_string(),
            self.qm_out_through_vents.to_string(),
            self.qm_in_through_leaks.to_string(),
            self.qm_out_through_leaks.to_string(),
            self.qm_in_through_stopped_fans.to_string(),
            self.qm_out_through_stopped_fans.to_string(),
            self.qm_in_through_comb.to_string(),
            self.qm_out_through_comb.to_string(),
            self.qm_in_through_passive_hybrid_ducts.to_string(),
            self.qm_out_through_passive_hybrid_ducts.to_string(),
            self.qm_sup_to_vent_zone.to_string(),
            self.qm_eta_from_vent_zone.to_string(),
            self.qm_in_effective_heat_recovery_saving_total.to_string(),
            self.qm_in.to_string(),
            self.qm_out.to_string(),
        ]
    }
}

impl From<VentilationDetailedResult> for Vec<StringOrNumber> {
    fn from(value: VentilationDetailedResult) -> Self {
        vec![
            value.timestep_index.into(),
            value.reporting_flag.to_string().into(),
            value.r_v_arg.into(),
            value.incoming_air_flow.into(),
            value.total_volume.into(),
            value.air_changes_per_hour.into(),
            value.temp_interior_air.into(),
            value.p_z_ref.into(),
            value.qm_in_through_window_opening.into(),
            value.qm_out_through_window_opening.into(),
            value.qm_in_through_vents.into(),
            value.qm_out_through_vents.into(),
            value.qm_in_through_leaks.into(),
            value.qm_out_through_leaks.into(),
            value.qm_in_through_stopped_fans.into(),
            value.qm_out_through_stopped_fans.into(),
            value.qm_in_through_comb.into(),
            value.qm_out_through_comb.into(),
            value.qm_in_through_passive_hybrid_ducts.into(),
            value.qm_out_through_passive_hybrid_ducts.into(),
            value.qm_sup_to_vent_zone.into(),
            value.qm_eta_from_vent_zone.into(),
            value.qm_in_effective_heat_recovery_saving_total.into(),
            value.qm_in.into(),
            value.qm_out.into(),
        ]
    }
}

#[derive(Debug, Error)]
#[error("Could not resolve an internal reference pressure for infiltration ventilation. Initial p_z_ref_guess: {initial_p_z_ref_guess}, temp_interior_air: {temp_interior_air}, r_w_arg: {r_w_arg:?}. Reported error: {reported_error}."
)]
pub struct InternalReferencePressureCalculationError {
    initial_p_z_ref_guess: f64,
    temp_interior_air: f64,
    r_w_arg: Option<f64>,
    reported_error: Cow<'static, str>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::controls::time_control::Control::{OnOffTime, SetpointTime};
    use crate::core::controls::time_control::{OnOffTimeControl, SetpointTimeControl};
    use crate::core::energy_supply::energy_supply::{EnergySupply, EnergySupplyBuilder};
    use crate::core::external_conditions::{
        DaylightSavingsConfig, ExternalConditions, ShadingSegment,
    };
    use crate::core::simulation_time::{SimulationTime, SimulationTimeIterator};
    use crate::core::space_heat_demand::ventilation::FacadeDirection::{
        Roof, Roof10, Roof10_30, Roof30, WindSeg2, WindSeg4,
    };
    use crate::input::{FuelType, MechanicalVentilationPosition, SetpointBoundsInput};
    use approx::assert_relative_eq;
    use parking_lot::lock_api::RwLock;
    use rstest::{fixture, rstest};
    use serde_json::json;

    const EIGHT_DECIMAL_PLACES: f64 = 1e-7;

    #[test]
    fn test_calculate_pressure_difference_at_an_airflow_path() {
        let h_path: f64 = 0.4;
        let c_p_path: f64 = 0.45;
        let u_site: f64 = 1.;
        let t_e: f64 = 294.95;
        let t_z: f64 = 299.15;
        let p_z_ref: f64 = 2.5;
        let result = calculate_pressure_difference_at_an_airflow_path(
            h_path, c_p_path, u_site, t_e, t_z, p_z_ref,
        );
        assert_relative_eq!(result, -2.2966793114, max_relative = EIGHT_DECIMAL_PLACES);
        // Use spreadsheet to find answer.
    }

    #[rstest]
    fn test_air_change_rate_to_flow_rate() {
        assert_relative_eq!(air_change_rate_to_flow_rate(3600., 1.), 1.);
        assert_relative_eq!(air_change_rate_to_flow_rate(120., 20.), 0.6666666666666666);
    }

    #[test]
    fn test_wind_speed_at_zone_level() {
        let c_rgh_site = 0.8;
        let u_10 = 10.;
        let result = wind_speed_at_zone_level(c_rgh_site, u_10, None, None, None);
        assert_eq!(result, 8.);
    }

    #[rstest]
    #[case(CombustionFuelType::Wood, CombustionApplianceType::OpenFireplace, 2.8)]
    #[case(CombustionFuelType::Gas, CombustionApplianceType::ClosedWithFan, 0.38)]
    #[case(
        CombustionFuelType::Gas,
        CombustionApplianceType::OpenGasFlueBalancer,
        0.78
    )]
    #[case(
        CombustionFuelType::Gas,
        CombustionApplianceType::OpenGasKitchenStove,
        3.35
    )]
    #[case(CombustionFuelType::Gas, CombustionApplianceType::OpenGasFire, 3.35)]
    #[case(CombustionFuelType::Oil, CombustionApplianceType::ClosedFire, 0.32)]
    #[case(CombustionFuelType::Coal, CombustionApplianceType::ClosedFire, 0.52)]
    fn test_get_fuel_flow_factor(
        #[case] fuel_type: CombustionFuelType,
        #[case] appliance_type: CombustionApplianceType,
        #[case] expected: f64,
    ) {
        assert_eq!(get_fuel_flow_factor(fuel_type, appliance_type), expected);
    }

    #[rstest]
    #[case(CombustionFuelType::Wood, CombustionApplianceType::OpenGasFire)]
    #[case(CombustionFuelType::Oil, CombustionApplianceType::OpenGasFire)]
    #[case(CombustionFuelType::Coal, CombustionApplianceType::OpenGasFire)]
    #[case(CombustionFuelType::Gas, CombustionApplianceType::ClosedFire)]
    #[should_panic]
    fn test_get_fuel_flow_factor_invalid_combinations(
        #[case] fuel_type: CombustionFuelType,
        #[case] appliance_type: CombustionApplianceType,
    ) {
        get_fuel_flow_factor(fuel_type, appliance_type);
    }

    #[rstest]
    #[case(
        CombustionAirSupplySituation::Outside,
        FlueGasExhaustSituation::IntoRoom,
        0.
    )]
    #[case(
        CombustionAirSupplySituation::RoomAir,
        FlueGasExhaustSituation::IntoRoom,
        0.
    )]
    #[case(
        CombustionAirSupplySituation::RoomAir,
        FlueGasExhaustSituation::IntoSeparateDuct,
        1.
    )]
    fn test_get_appliance_system_factor(
        #[case] supply_situation: CombustionAirSupplySituation,
        #[case] exhaust_situation: FlueGasExhaustSituation,
        #[case] expected: f64,
    ) {
        assert_eq!(
            get_appliance_system_factor(supply_situation, exhaust_situation),
            expected
        );
    }

    #[test]
    #[should_panic]
    fn test_get_appliance_system_factor_with_invalid_combination() {
        get_appliance_system_factor(
            CombustionAirSupplySituation::RoomAir,
            FlueGasExhaustSituation::IntoMechVent,
        );
    }

    #[test]
    fn test_adjust_air_density_for_altitude() {
        let h_alt = 10.; // meters
        let expected = 1.2028621569154314; // Pa
        let result = adjust_air_density_for_altitude(h_alt);
        assert_relative_eq!(result, expected); // Use spreadsheet to find answer.
    }

    #[test]
    fn test_air_density_at_temp() {
        let temperature = 300.; // K
        let air_density_adjusted_for_alt = 1.2; // kg/m^3
        let expected = 1.1725999999999999; // kg/m^3
        let result = air_density_at_temp(temperature, air_density_adjusted_for_alt);
        assert_relative_eq!(result, expected);
    }

    #[test]
    fn test_convert_volume_flow_rate_to_mass_flow_rate() {
        let qv = 1000.; // m ^ 3 / h
        let temperature = 300.; // K
        let p_a_alt = p_a_ref();
        let expected = 1176.5086666666666; // kg / h
        let result = convert_volume_flow_rate_to_mass_flow_rate(qv, temperature, p_a_alt);
        assert_eq!(result, expected);
    }

    #[test]
    fn test_convert_mass_flow_rate_to_volume_flow_rate() {
        let qm = 1200.; // kg / h
        let temperature = 300.; // K
        let p_a_alt = p_a_ref();
        let expected = 1019.9669870685186; // m ^ 3 / h
        let result = convert_mass_flow_rate_to_volume_flow_rate(qm, temperature, p_a_alt);
        assert_eq!(result, expected);
    }

    #[test]
    fn test_convert_to_mass_air_flow_rate() {
        let qv_in = 30.; // m ^ 3 / h
        let qv_out = 40.; // m ^ 3 / h
        let t_e = 300.; // K
        let t_z = 295.; // K
        let p_a_alt = p_a_ref();
        let expected_qm_in = 35.29526; // kg / h
        let expected_qm_out = 47.85797966101694; // kg / h
        let (qm_in, qm_out) = convert_to_mass_air_flow_rate(qv_in, qv_out, t_e, t_z, p_a_alt);
        assert_relative_eq!(qm_in, expected_qm_in);
        assert_relative_eq!(qm_out, expected_qm_out);
    }

    #[test]
    fn test_ter_class_to_roughness_coeff() {
        let z = 2.5;
        assert_eq!(
            terrain_class_to_roughness_coeff(&TerrainClass::OpenWater, z),
            0.9386483560365819
        );
        assert_eq!(
            terrain_class_to_roughness_coeff(&TerrainClass::OpenField, z),
            0.8325850605880374
        );
        assert_eq!(
            terrain_class_to_roughness_coeff(&TerrainClass::Suburban, z),
            0.7223511561212699
        );
        assert_eq!(
            terrain_class_to_roughness_coeff(&TerrainClass::Urban, z),
            0.6654212933375474
        );
    }

    #[test]
    fn test_orientation_difference() {
        // test simple cases
        assert_eq!(
            Orientation360::orientation_difference(0.0.into(), 90.0.into()),
            90.
        );
        assert_eq!(
            Orientation360::orientation_difference(100.0.into(), 90.0.into()),
            10.
        );
        // test handling of out of range input
        // (see test_orientation_difference_with_out_of_range_input below)
        // test cases where shortest angle crosses North
        assert_eq!(
            Orientation360::orientation_difference(0.0.into(), 310.0.into()),
            50.
        );
        assert_eq!(
            Orientation360::orientation_difference(300.0.into(), 10.0.into()),
            70.
        );
    }

    #[test]
    fn test_get_facade_direction() {
        assert_eq!(
            get_facade_direction(true, 0.0.into(), 5., 0.0.into()).unwrap(),
            FacadeDirection::Roof10
        );
        assert_eq!(
            get_facade_direction(true, 0.0.into(), 20., 0.0.into()).unwrap(),
            FacadeDirection::Roof10_30
        );
        assert_eq!(
            get_facade_direction(true, 0.0.into(), 45., 0.0.into()).unwrap(),
            FacadeDirection::Roof30
        );
        assert_eq!(
            get_facade_direction(true, 0.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg1
        );
        assert_eq!(
            get_facade_direction(true, 60.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg2
        );
        assert_eq!(
            get_facade_direction(true, 90.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg3
        );
        assert_eq!(
            get_facade_direction(true, 140.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg4
        );
        assert_eq!(
            get_facade_direction(true, 160.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg5
        );
        assert_eq!(
            get_facade_direction(false, 0.0.into(), 45., 0.0.into()).unwrap(),
            FacadeDirection::Roof
        );
        assert_eq!(
            get_facade_direction(false, 0.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg1
        );
        assert_eq!(
            get_facade_direction(false, 60.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg2
        );
        assert_eq!(
            get_facade_direction(false, 90.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg3
        );
        assert_eq!(
            get_facade_direction(false, 140.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg4
        );
        assert_eq!(
            get_facade_direction(false, 160.0.into(), 70., 0.0.into()).unwrap(),
            FacadeDirection::WindSeg5
        );
    }

    #[test]
    fn test_get_pressure_coefficient() {
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Open,
                10.,
                0.0.into(),
                0.0.into(),
                70.
            )
            .unwrap(),
            0.70
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Normal,
                10.,
                0.0.into(),
                45.0.into(),
                70.
            )
            .unwrap(),
            0.1
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Shielded,
                10.,
                0.0.into(),
                90.0.into(),
                70.
            )
            .unwrap(),
            -0.25
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Open,
                30.,
                0.0.into(),
                135.0.into(),
                70.
            )
            .unwrap(),
            -0.47
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Normal,
                30.,
                0.0.into(),
                180.0.into(),
                70.
            )
            .unwrap(),
            -0.34
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Shielded,
                30.,
                0.0.into(),
                0.0.into(),
                70.
            )
            .unwrap(),
            0.49
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Open,
                60.,
                0.0.into(),
                0.0.into(),
                70.
            )
            .unwrap(),
            0.49
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                true,
                VentilationShieldClass::Normal,
                30.,
                90.0.into(),
                0.0.into(),
                70.
            )
            .unwrap(),
            -0.61
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                false,
                VentilationShieldClass::Normal,
                10.,
                0.0.into(),
                0.0.into(),
                70.
            )
            .unwrap(),
            0.05
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                false,
                VentilationShieldClass::Normal,
                10.,
                0.0.into(),
                0.0.into(),
                45.
            )
            .unwrap(),
            0.00
        );
        assert_relative_eq!(
            get_pressure_coefficient_from_pitch_and_orientation(
                false,
                VentilationShieldClass::Normal,
                15.,
                270.0.into(),
                10.0.into(),
                90.
            )
            .unwrap(),
            -0.05
        );
    }

    #[rstest]
    fn test_create_infiltration_ventilation(
        energy_supply: EnergySupply,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let infiltration_ventilation_input: InfiltrationVentilationInput =
            serde_json::from_value(json!({
                "cross_vent_possible": true,
                "shield_class": "Normal",
                "terrain_class": "OpenField",
                "ventilation_zone_base_height": 2.5,
                "altitude": 30,
                "Vents": {
                    "vent1": {
                        "mid_height_air_flow_path": 1.5,
                        "area_cm2": 100,
                        "pressure_difference_ref": 20,
                        "orientation360": 180,
                        "pitch": 60,
                    }
                },
                "Leaks": {
                    "ventilation_zone_height": 6,
                    "test_pressure": 50,
                    "test_result": 1.2,
                    "env_area": 220,
                },
                // "CombustionAppliances": {
                //     "Fireplace": {
                //         "supply_situation": "room_air",
                //         "exhaust_situation": "into_separate_duct",
                //         "fuel_type": "wood",
                //         "appliance_type": "open_fireplace",
                //     }
                // }, // CombustionAppliances is no longer a field on this type, but present in upstream fixture JSON erroneously
                "MechanicalVentilation": {
                    "mechvent1": {
                        "sup_air_flw_ctrl": "ODA",
                        "sup_air_temp_ctrl": "NO_CTRL",
                        "vent_type": "Centralised continuous MEV",
                        "SFP": 1.5,
                        "EnergySupply": "mains elec",
                        "design_outdoor_air_flow_rate": 80,
                        "orientation360": 180,
                        "pitch": 90,
                        "mid_height_air_flow_path": 2,
                        "Control": "min_temp",
                    },
                    "mechvent2": {
                        "sup_air_flw_ctrl": "ODA",
                        "sup_air_temp_ctrl": "NO_CTRL",
                        "vent_type": "MVHR",
                        "mvhr_eff": 0.80,
                        "SFP": 1.5,
                        "EnergySupply": "mains elec",
                        "design_outdoor_air_flow_rate": 80,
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
                                "cross_section_shape": "rectangular",
                                "duct_perimeter_mm": 300,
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
                    },
                    "mechvent3": {
                        "sup_air_flw_ctrl": "ODA",
                        "sup_air_temp_ctrl": "NO_CTRL",
                        "vent_type": "Positive input ventilation",
                        "SFP": 1.5,
                        "EnergySupply": "mains elec",
                        "design_outdoor_air_flow_rate": 80,
                        "orientation360": 180,
                        "pitch": 90,
                        "mid_height_air_flow_path": 2,
                    },
                },
            }))
            .unwrap();
        let zone_input: ZoneDictionary = serde_json::from_value(json!({
            "zone 1": {
                "SpaceHeatSystem": "zone 1 radiators",
                "ThermalBridging": {},
                "area": 80.0,
                "volume": 250.0,
                "temp_setpnt_init": 21.0,
                "BuildingElement": {
                    "wall 0": {
                        "type": "BuildingElementOpaque",
                        "solar_absorption_coeff": 0.6,
                        "thermal_resistance_construction": 0.7,
                        "areal_heat_capacity": 19000,
                        "mass_distribution_class": "IE",
                        "pitch": 90,
                        "orientation360": 90,
                        "base_height": 0,
                        "height": 2.5,
                        "width": 10,
                        "area": 20.0,
                    },
                    "wall 1": {
                        "type": "BuildingElementOpaque",
                        "solar_absorption_coeff": 0.62,
                        "thermal_resistance_construction": 0.72,
                        "areal_heat_capacity": 19200,
                        "mass_distribution_class": "E",
                        "pitch": 50,
                        "orientation360": 0,
                        "base_height": 0,
                        "height": 2.5,
                        "width": 8,
                        "area": 20.0,
                    },
                    "wall 2": {
                        "type": "BuildingElementOpaque",
                        "solar_absorption_coeff": 0.62,
                        "thermal_resistance_construction": 0.72,
                        "areal_heat_capacity": 19200,
                        "mass_distribution_class": "E",
                        "pitch": 40,
                        "orientation360": 0,
                        "base_height": 0,
                        "height": 2.5,
                        "width": 8,
                        "area": 20.0,
                    },
                    "window 0": {
                        "type": "BuildingElementTransparent",
                        "Control_WindowOpenable": "_window_opening_closedsleeping",
                        "thermal_resistance_construction": 0.4,
                        "pitch": 90,
                        "orientation360": 90,
                        "g_value": 0.75,
                        "frame_area_fraction": 0.25,
                        "base_height": 1,
                        "height": 1.25,
                        "width": 4,
                        "window_part_list": [{
                            "free_area_height": 1.6,
                            "mid_height": 1.5,
                            "max_window_open_area": 3,
                        }],
                        "shading": [
                            {"type": "overhang", "depth": 0.5, "distance": 0.5},
                            {"type": "sidefinleft", "depth": 0.25, "distance": 0.1},
                            {"type": "sidefinright", "depth": 0.25, "distance": 0.1},
                        ],
                    },
                    "Window 1": {
                        "type": "BuildingElementTransparent",
                        "Control_WindowOpenable": "_window_opening_closedsleeping",
                        "thermal_resistance_construction": 0.4,
                        "pitch": 50,
                        "orientation360": 90,
                        "g_value": 0.75,
                        "frame_area_fraction": 0.25,
                        "base_height": 1,
                        "height": 1.25,
                        "width": 4,
                        "free_area_height": 1.6,
                        "mid_height": 1.5,
                        "max_window_open_area": 3,
                        "window_part_list": [
                            {
                                "free_area_height": 1.6,
                                "mid_height": 1.5,
                                "max_window_open_area": 3,
                            }
                        ],
                        "shading": [],
                    },
                },
        }}))
        .unwrap();
        let energy_supplies =
            IndexMap::from([("mains elec".into(), Arc::new(RwLock::new(energy_supply)))]);
        let control1 =
            SetpointTime(SetpointTimeControl::new(vec![], 0, 1., None, None, 1., None).into());
        let control2 = OnOffTime(OnOffTimeControl::new(vec![], 0, 1.).into());
        let controls: Controls = Controls::new(
            vec![],
            IndexMap::from([
                ("min_temp".into(), control1),
                ("_window_opening_closedsleeping".into(), control2),
            ]),
        );
        let infiltration_ventilation = InfiltrationVentilation::create(
            &infiltration_ventilation_input,
            &zone_input,
            true,
            &energy_supplies,
            &controls,
            None,
            None,
            None,
        )
        .unwrap();

        assert!(infiltration_ventilation.f_cross);
        assert_eq!(
            infiltration_ventilation.shield_class,
            VentilationShieldClass::Normal
        );
        assert_eq!(infiltration_ventilation.ventilation_zone_height, 6.);
        assert_eq!(infiltration_ventilation.c_rgh_site, 0.8930912695005592);
        assert!(infiltration_ventilation.detailed_output_heating_cooling);
        assert_eq!(infiltration_ventilation.p_a_alt, 1.200588938687906);
        assert_eq!(infiltration_ventilation.total_volume, 250.);
        assert_eq!(infiltration_ventilation.windows.len(), 2);
        assert_eq!(infiltration_ventilation.vents.len(), 1);
        assert_eq!(infiltration_ventilation.leaks.len(), 5);
        assert_eq!(infiltration_ventilation.mech_vents.len(), 3);

        for leak in &infiltration_ventilation.leaks {
            assert_eq!(leak.a_roof, 45.);
        }

        for leak in &infiltration_ventilation.leaks {
            assert_eq!(leak.a_facades, 25.);
        }

        assert!(infiltration_ventilation.mech_vents[0]
            .ctrl_intermittent_mev
            .is_some());
        assert!(infiltration_ventilation.mech_vents[1]
            .ctrl_intermittent_mev
            .is_none());
        assert!(infiltration_ventilation.mech_vents[2]
            .ctrl_intermittent_mev
            .is_none());

        // Test removing window controls
        assert!(infiltration_ventilation.windows[0]
            .on_off_ctrl_obj
            .is_some());

        let mut zone_input_copy = zone_input.clone();
        zone_input_copy["zone 1"].building_elements["window 0"].remove_window_openable_control();
        let energy_supply = EnergySupplyBuilder::new(
            FuelType::Electricity,
            simulation_time_iterator.total_steps(),
        )
        .build()
        .unwrap();
        let energy_supplies =
            IndexMap::from([("mains elec".into(), Arc::new(RwLock::new(energy_supply)))]);

        let infiltration_ventilation = InfiltrationVentilation::create(
            &infiltration_ventilation_input,
            &zone_input_copy,
            true,
            &energy_supplies,
            &controls,
            None,
            None,
            None,
        )
        .unwrap();

        assert!(infiltration_ventilation.windows[0]
            .on_off_ctrl_obj
            .is_none());

        // Test without walls
        assert_eq!(infiltration_ventilation.leaks[4].facade_direction, Roof30);

        let mut zone_input_copy = zone_input.clone();
        if let Some(zone) = zone_input_copy.get_mut("zone 1") {
            zone.building_elements.shift_remove("wall 1");
            zone.building_elements.shift_remove("wall 2");
        }
        let energy_supply = EnergySupplyBuilder::new(
            FuelType::Electricity,
            simulation_time_iterator.total_steps(),
        )
        .build()
        .unwrap();
        let energy_supplies =
            IndexMap::from([("mains elec".into(), Arc::new(RwLock::new(energy_supply)))]);
        let infiltration_ventilation = InfiltrationVentilation::create(
            &infiltration_ventilation_input,
            &zone_input_copy,
            true,
            &energy_supplies,
            &controls,
            None,
            None,
            None,
        )
        .unwrap();

        assert_eq!(infiltration_ventilation.leaks[4].facade_direction, Roof10);

        // tests for combustion appliances not relevant as this type has been removed

        // Test with leakage through a stopped intermittent extract fan
        let mut leakage_infiltration_ventilation = infiltration_ventilation_input.clone();
        leakage_infiltration_ventilation.mechanical_ventilation["mechvent1"].vent_data =
            MechVentDataInput::IntermittentMev {
                position_exhaust: MechanicalVentilationPosition {
                    orientation360: Default::default(),
                    pitch: 0.0,
                    mid_height_air_flow_path: 0.0,
                }, // position_exhaust must be set, but giving a default set of field values here
                leakage_when_stopped: serde_json::from_value(json!({
                    "back_draught_protection": "external terminal",
                    "diameter": "100 mm",
                }))
                .unwrap(),
            };
        let energy_supplies = IndexMap::from([(
            arcstr::literal!("mains elec"),
            Arc::new(RwLock::new(
                EnergySupplyBuilder::new(
                    FuelType::Electricity,
                    simulation_time_iterator.total_steps(),
                )
                .build()
                .unwrap(),
            )),
        )]);

        let infiltration_ventilation = InfiltrationVentilation::create(
            &leakage_infiltration_ventilation,
            &zone_input,
            true,
            &energy_supplies,
            &controls,
            None,
            None,
            None,
        )
        .unwrap();

        let stopped_fan_leakage = infiltration_ventilation.mech_vents()[0]
            .stopped_fan_leakage
            .unwrap();

        assert_relative_eq!(
            stopped_fan_leakage.calculate_volume_flow_rate(-20.0, 1.0),
            -39.093016923755286
        );

        // Test without leakage through a stopped fan
        let energy_supplies = IndexMap::from([(
            arcstr::literal!("mains elec"),
            Arc::new(RwLock::new(
                EnergySupplyBuilder::new(
                    FuelType::Electricity,
                    simulation_time_iterator.total_steps(),
                )
                .build()
                .unwrap(),
            )),
        )]);

        let infiltration_ventilation = InfiltrationVentilation::create(
            &infiltration_ventilation_input,
            &zone_input,
            true,
            &energy_supplies,
            &controls,
            None,
            None,
            None,
        )
        .unwrap();

        assert!(infiltration_ventilation.mech_vents()[0]
            .stopped_fan_leakage
            .is_none());
    }

    #[fixture]
    fn simulation_time_iterator() -> SimulationTimeIterator {
        SimulationTime::new(0.0, 2.0, 1.0).iter()
    }

    #[fixture]
    fn wind_speeds() -> Vec<f64> {
        vec![3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4]
    }

    #[fixture]
    fn wind_directions() -> Vec<f64> {
        vec![200., 220., 230., 240., 250., 260., 260., 270.]
    }

    #[fixture]
    fn air_temps() -> Vec<f64> {
        vec![0.0, 2.5, 5.0, 7.5, 10.0, 12.5, 15.0, 20.0]
    }

    #[fixture]
    fn external_conditions(
        simulation_time_iterator: SimulationTimeIterator,
    ) -> Arc<ExternalConditions> {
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
        Arc::new(ExternalConditions::new(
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
        ))
    }

    fn create_window(ctrl: Option<Arc<OnOffTimeControl>>, altitude: f64) -> Window {
        Window::new(
            vec![WindowPartInput {
                mid_height: 1.5,
                free_area_height: 1.6,
                max_window_open_area: 3.0,
            }],
            0.0.into(),
            90.,
            altitude,
            ctrl,
            0.,
        )
    }

    fn ctrl_that_is_on(simulation_time_iterator: &SimulationTimeIterator) -> Arc<OnOffTimeControl> {
        OnOffTimeControl::new(vec![Some(true)], simulation_time_iterator.current_day(), 1.).into()
    }

    fn ctrl_that_is_off(
        simulation_time_iterator: &SimulationTimeIterator,
    ) -> Arc<OnOffTimeControl> {
        OnOffTimeControl::new(
            vec![Some(false)],
            simulation_time_iterator.current_day(),
            1.,
        )
        .into()
    }

    #[rstest]
    /// A single openable section splits into two virtual divisions at
    /// ±h_fa/4 around its mid-height. The mass flow sums their contributions
    /// per equations 53, 54, 56 and 57 of BS EN 16798-7."""
    fn test_calculate_flow_from_internal_p_for_window(
        air_temps: Vec<f64>,
        wind_directions: Vec<f64>,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let u_site = 5.0;
        let t_z = 293.15;
        let p_z_ref = 1.;
        let f_cross = true;
        let shield_class = VentilationShieldClass::Open;
        let r_w_arg = 0.5;
        let ctrl = ctrl_that_is_on(&simulation_time_iterator);
        let window = create_window(Some(ctrl), 0.);

        let (qm_in, qm_out) = window
            .calculate_flow_from_internal_p(
                wind_directions[0].into(),
                u_site,
                celsius_to_kelvin(air_temps[0]).unwrap(),
                t_z,
                p_z_ref,
                f_cross,
                shield_class,
                Some(r_w_arg),
                simulation_time_iterator.current_iteration(),
            )
            .unwrap();

        assert_relative_eq!(qm_in, 0.);
        // Two divisions at section mid-height (1.5 m) ± h_fa/4 (0.4 m), summing
        // equation-53 flows. Both divisions are outflow under these inputs.
        // self.assertAlmostEqual(qm_out, -13193.282685996954)
        assert_relative_eq!(
            qm_out,
            -13193.282685996954,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    fn test_calculate_flow_from_internal_p_no_ctrl(
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let wind_direction = 10.0.into();
        let u_site = 10.;
        let t_e = 290.;
        let t_z = 300.;
        let p_z_ref = 1.;
        let f_cross = true;
        let shield_class = VentilationShieldClass::Open;
        let r_w_arg = 1.;
        let window = create_window(None, 0.);

        let (qm_in, qm_out) = window
            .calculate_flow_from_internal_p(
                wind_direction,
                u_site,
                t_e,
                t_z,
                p_z_ref,
                f_cross,
                shield_class,
                Some(r_w_arg),
                simulation_time_iterator.current_iteration(),
            )
            .unwrap();

        assert_relative_eq!(qm_in, 0.);
        assert_relative_eq!(qm_out, 0.);
    }

    #[rstest]
    fn test_calculate_flow_from_internal_p_ctrl_off_for_window(
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let wind_direction = 10.0.into();
        let u_site = 10.;
        let t_e = 290.;
        let t_z = 300.;
        let p_z_ref = 1.;
        let f_cross = true;
        let shield_class = VentilationShieldClass::Open;
        let r_w_arg = 1.;
        let ctrl = ctrl_that_is_off(&simulation_time_iterator);
        let window = create_window(Some(ctrl), 0.);

        let (qm_in, qm_out) = window
            .calculate_flow_from_internal_p(
                wind_direction,
                u_site,
                t_e,
                t_z,
                p_z_ref,
                f_cross,
                shield_class,
                Some(r_w_arg),
                simulation_time_iterator.current_iteration(),
            )
            .unwrap();

        assert_relative_eq!(qm_in, 0.);
        assert_relative_eq!(qm_out, 0.);
    }

    #[rstest]
    /// A fixed (non-openable) window has an empty window_part_list and
    /// contributes no window-driven airflow, even with its control on.
    fn test_no_openable_sections_contributes_no_flow(
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let window = Window::new(vec![], Orientation360::new(0.).unwrap(), 90., 0., None, 0.);

        let (qm_in, qm_out) = window
            .calculate_flow_from_internal_p(
                Orientation360::new(10.).unwrap(),
                10.,
                290.,
                300.,
                1.,
                true,
                VentilationShieldClass::Open,
                Some(1.),
                simulation_time_iterator.current_iteration(),
            )
            .unwrap();

        assert_relative_eq!(qm_in, 0.);
        assert_relative_eq!(qm_out, 0.);
    }

    #[fixture]
    fn window_part() -> WindowPart {
        WindowPart::new(0.9, 1.5, 2.0, 0.0)
    }

    // Test for the openable-section class introduced for BS EN 16798-7 Option 3.

    #[rstest]
    /// Open area = R_w_arg × max_opening_area (equation 40).
    fn test_calculate_open_area(window_part: WindowPart) {
        let r_w_arg = 0.5;

        assert_relative_eq!(
            window_part.calculate_open_area(r_w_arg),
            1.0,
            max_relative = EIGHT_DECIMAL_PLACES
        );
        let r_w_arg = 1.0;
        assert_relative_eq!(
            window_part.calculate_open_area(r_w_arg),
            2.0,
            max_relative = EIGHT_DECIMAL_PLACES
        );
        let r_w_arg = 0.0;
        assert_relative_eq!(
            window_part.calculate_open_area(r_w_arg),
            0.0,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    /// C_w_path = 3600·C_D·A_w·(2/p_a_ref)^n_w (equation 54).
    fn test_calculate_flow_coeff(window_part: WindowPart) {
        // 3600 · 0.67 · (0.5·2.0) · (2/1.204)^0.5 = 3108.7017512255966
        let expected_output = 3108.7017512255966;
        assert_relative_eq!(
            window_part.calculate_flow_coeff(0.5),
            expected_output,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    /// Annex B default N_w;div=1 ⇒ 2 divisions are constructed for each
    fn test_default_two_divisions_built(window_part: WindowPart) {
        assert_eq!(window_part.divisions.len(), 2);
    }

    #[fixture]
    fn window_division() -> WindowDivision {
        WindowDivision::new(1., 1.6, 1, 0.)
    }

    //    Tests for the virtual-division class that runs BS EN 16798-7 equation 55.
    //
    //   `N_w;div` is hard-coded to the Annex B.3.3.10 value of 1 (two divisions per
    //    openable section), so every WindowDivision constructed by the production code
    //    is either the lower or upper strip of a section.

    #[rstest]
    /// For a section with free area height 0.9 m centred at 1.5 m, the two
    /// divisions sit at 1.5 ∓ h_fa/4 = 1.275 m and 1.725 m.
    fn test_equation_55_distribution() {
        let section_mid_height = 1.5;
        let free_area_height = 0.9;
        // Section mid-height − h_fa/4 = 1.5 − 0.225 = 1.275
        assert_relative_eq!(
            WindowDivision::calculate_height_for_delta_p_w_div_path(
                section_mid_height,
                free_area_height,
                1
            ),
            1.275
        );
        // Section mid-height + h_fa/4 = 1.5 + 0.225 = 1.725
        assert_relative_eq!(
            WindowDivision::calculate_height_for_delta_p_w_div_path(
                section_mid_height,
                free_area_height,
                2
            ),
            1.725
        );
    }

    #[rstest]
    /// Flow through one division: C_w_path / 2 · sign(Δp) · |Δp|^0.5.
    ///
    /// With C_w_path = 4663.05 split into two divisions, each carries half the
    /// coefficient. The Δp at the division's airflow path height drives the
    /// non-linear flow per equation 53.
    fn test_calculate_ventilation_through_windows_using_internal_p(
        window_division: WindowDivision,
    ) {
        // Division j=1 sits at mid_height − h_fa/4 = 1.0 − 0.4 = 0.6 m.
        // The Δp at this height with the given wind/temperatures and C_w_path/2
        // yields qv = -6474.027827494242 per equation 53.

        assert_relative_eq!(
            window_division.calculate_ventilation_through_windows_using_internal_p(
                3.7, 273.15, 293.15, 4663.05, 1.0, -0.7,
            ),
            -6474.027827494242,
        );
    }

    #[fixture]
    fn vent() -> Vent {
        Vent::new(1., 100., 20., 0.0.into(), 90., 0., 0.)
    }

    #[rstest]
    fn test_calculate_vent_opening_free_area(vent: Vent) {
        let r_v_arg = 0.5;
        let expected_output = 50.;
        assert_eq!(
            vent.calculate_vent_opening_free_area(r_v_arg),
            expected_output,
        );
    }

    #[rstest]
    fn test_calculate_flow_coeff_for_vent(vent: Vent) {
        let r_v_arg = 1.;
        let expected_output = 27.8391201602292;
        assert_relative_eq!(
            vent.calculate_flow_coeff_for_vent(r_v_arg),
            expected_output,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    fn test_calculate_ventilation_through_vents_using_internal_p(vent: Vent) {
        let u_site = 3.7;
        let t_e = 273.15;
        let t_z = 293.15;
        let c_vent_path = 27.8391201602292;
        let c_p_path = -0.7;
        let p_z_ref = 1.;
        let expected_output = -79.01694696980;

        assert_relative_eq!(
            vent.calculate_ventilation_through_vents_using_internal_p(
                u_site,
                t_e,
                t_z,
                c_vent_path,
                c_p_path,
                p_z_ref
            ),
            expected_output,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    // in Python this is test_calculate_flow_from_internal_p
    fn test_calculate_flow_from_internal_p_for_vents(
        vent: Vent,
        wind_directions: Vec<f64>,
        air_temps: Vec<f64>,
    ) {
        let u_site = 3.7;
        let t_z = 293.15;
        let p_z_ref = 1.;
        let f_cross = true;
        let shield_class = VentilationShieldClass::Open;
        let r_v_arg = 1.;

        let (qm_in_through_vent, qm_out_through_vent) = vent
            .calculate_flow_from_internal_p(
                wind_directions[0].into(),
                u_site,
                celsius_to_kelvin(air_temps[0]).unwrap(),
                t_z,
                p_z_ref,
                f_cross,
                shield_class,
                r_v_arg,
            )
            .unwrap();

        assert_relative_eq!(qm_in_through_vent, 0.);
        assert_relative_eq!(
            qm_out_through_vent,
            -63.894177841661275,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[fixture]
    fn leaks() -> Leaks {
        Leaks::new(
            1.,
            50.,
            1.2,
            FacadeDirection::WindSeg4,
            100.,
            120.,
            220.,
            0.,
            0.,
        )
    }

    #[rstest]
    fn test_calculate_flow_coeff_for_leak(leaks: Leaks) {
        let expected_result = 2.6490460494125543;
        assert_relative_eq!(leaks.calculate_flow_coeff_for_leak(), expected_result);
    }

    #[rstest]
    fn test_calculate_ventilation_through_leaks_using_internal_p(leaks: Leaks) {
        let u_site = 3.7;
        let t_e = 273.15;
        let t_z = 293.15;
        let c_p_path = -0.7;
        let p_z_ref = 1.;
        let expected_output = -10.653145805095907;

        assert_relative_eq!(
            leaks.calculate_ventilation_through_leaks_using_internal_p(
                u_site, t_e, t_z, c_p_path, p_z_ref
            ),
            expected_output,
            max_relative = EIGHT_DECIMAL_PLACES
        );
    }

    #[rstest]
    // in Python this test is named test_calculate_flow_from_internal_p
    fn test_calculate_flow_from_internal_p_for_leaks(leaks: Leaks, air_temps: Vec<f64>) {
        let u_site = 3.7;
        let t_z = 293.15;
        let p_z_ref = 1.;
        let f_cross = true;
        let shield_class = VentilationShieldClass::Open;

        let (qm_in_through_leaks, qm_out_through_leaks) = leaks
            .calculate_flow_from_internal_p(
                u_site,
                celsius_to_kelvin(air_temps[0]).unwrap(),
                t_z,
                p_z_ref,
                f_cross,
                shield_class,
            )
            .unwrap();

        assert_relative_eq!(qm_in_through_leaks, 0.);
        assert_relative_eq!(qm_out_through_leaks, -9.825840128169913);
    }

    #[fixture]
    fn combustion_appliances() -> CombustionAppliances {
        CombustionAppliances::new(
            CombustionAirSupplySituation::RoomAir,
            FlueGasExhaustSituation::IntoSeparateDuct,
            CombustionFuelType::Wood,
            CombustionApplianceType::OpenFireplace,
        )
    }

    #[rstest]
    fn test_calculate_air_flow_req_for_comb_appliance(combustion_appliances: CombustionAppliances) {
        let f_op_comp = 1.;
        let p_h_fi = 1.;
        let (q_in_comb, q_out_comb) =
            combustion_appliances.calculate_air_flow_req_for_comb_appliance(f_op_comp, p_h_fi);

        assert_relative_eq!(q_in_comb, 0.);
        assert_relative_eq!(q_out_comb, -10.08);
    }

    #[rstest]
    fn test_calculate_air_flow_req_for_comb_appliance_no_op_comp(
        combustion_appliances: CombustionAppliances,
    ) {
        let f_op_comp = 0.;
        let p_h_fi = 1.;
        let (q_in_comb, q_out_comb) =
            combustion_appliances.calculate_air_flow_req_for_comb_appliance(f_op_comp, p_h_fi);

        assert_relative_eq!(q_in_comb, 0.);
        assert_relative_eq!(q_out_comb, 0.);
    }

    #[fixture]
    fn energy_supply(simulation_time_iterator: SimulationTimeIterator) -> EnergySupply {
        create_energy_supply(&simulation_time_iterator)
    }

    fn create_energy_supply(simulation_time_iterator: &SimulationTimeIterator) -> EnergySupply {
        EnergySupplyBuilder::new(
            FuelType::Electricity,
            simulation_time_iterator.total_steps(),
        )
        .build()
        .unwrap()
    }

    #[fixture]
    fn ductwork() -> Vec<Ductwork> {
        let duct_perimeter = 0.9;
        let internal_diameter = 0.25;
        let external_diameter = 0.27;
        let length = 0.4;
        let k_insulation = 0.02;
        let thickness_insulation = 0.022;
        let reflective = false;

        vec![
            Ductwork::new(
                DuctShape::Circular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Exhaust,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Circular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Intake,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Circular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Supply,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Circular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Extract,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Rectangular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Exhaust,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Rectangular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Intake,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Rectangular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Supply,
            )
            .unwrap(),
            Ductwork::new(
                DuctShape::Rectangular,
                duct_perimeter.into(),
                internal_diameter.into(),
                external_diameter.into(),
                length,
                k_insulation,
                thickness_insulation,
                reflective,
                DuctType::Extract,
            )
            .unwrap(),
        ]
    }

    #[fixture]
    fn energy_supply_connection(energy_supply: EnergySupply) -> EnergySupplyConnection {
        let energy_supply = Arc::new(RwLock::new(energy_supply));
        EnergySupply::connection(energy_supply.clone(), "mech_vent_fans").unwrap()
    }

    #[fixture]
    fn mechanical_ventilation(
        energy_supply_connection: EnergySupplyConnection,
        ductwork: Vec<Ductwork>,
    ) -> MechanicalVentilation {
        MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.,
            3.4,
            MechVentData::Mvhr {
                orientation_intake: 180.0.into(),
                pitch_intake: 90.,
                h_path_intake: 3.,
                h_path_exhaust: 2.,
                orientation_exhaust: 0.0.into(),
                pitch_exhaust: 90.,
            },
            1.5,
            0.5,
            energy_supply_connection,
            250.,
            0.,
            3.,
            None,
            Some(0.8),
            None,
            1.,
            MVHRLocation::Inside.into(),
            ductwork.into(),
            None,
            None,
        )
        .unwrap()
    }

    #[rstest]
    fn test_mvhr_positions(mechanical_ventilation: MechanicalVentilation) {
        let MechVentData::Mvhr {
            orientation_intake,
            pitch_intake,
            h_path_intake,
            h_path_exhaust,
            orientation_exhaust,
            pitch_exhaust,
        } = mechanical_ventilation.vent_data
        else {
            panic!("MVHR type was picked in fixture but not found in test");
        };
        assert_eq!(orientation_intake.angle(), 180.);
        assert_eq!(pitch_intake, 90.);
        assert_eq!(h_path_intake, 3.);
        assert_eq!(mechanical_ventilation.z_intake.unwrap(), 6.); // 3 + 3
        assert_eq!(orientation_exhaust.angle(), 0.);
        assert_eq!(pitch_exhaust, 90.);
        assert_eq!(h_path_exhaust, 2.);
        assert_eq!(mechanical_ventilation.z_exhaust, Some(5.)); // 2 + 3
    }

    #[fixture]
    fn ctrl_intermittent_mev(
        simulation_time_iterator: SimulationTimeIterator,
    ) -> SetpointTimeControl {
        SetpointTimeControl::new(
            vec![
                21.0.into(),
                None,
                None,
                21.0.into(),
                None,
                21.0.into(),
                25.0.into(),
                15.0.into(),
            ],
            0,
            simulation_time_iterator.step_in_hours(),
            SetpointBoundsInput::MinOnly { setpoint_min: 16.0 }.into(),
            None,
            1.,
            None,
        )
    }

    // Test that MEV systems only use exhaust position
    #[rstest]
    fn test_mev_position(
        energy_supply_connection: EnergySupplyConnection,
        ctrl_intermittent_mev: SetpointTimeControl,
    ) {
        let mechvent_mev = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.0,
            3.4,
            MechVentData::CentralisedContinuousMev {
                h_path_exhaust: 2.5,
                orientation_exhaust: 90.0.into(),
                pitch_exhaust: 90.,
            },
            1.5,
            0.5,
            energy_supply_connection,
            250.0,
            0.0,
            3.,
            Some(ctrl_intermittent_mev.into()),
            None,
            None,
            1.0,
            None,
            None,
            None,
            None,
        )
        .unwrap();
        let MechVentData::CentralisedContinuousMev {
            h_path_exhaust,
            orientation_exhaust,
            pitch_exhaust,
        } = mechvent_mev.vent_data
        else {
            panic!("CentralisedContinuousMev type was expected but not found");
        };
        assert_eq!(orientation_exhaust.angle(), 90.);
        assert_eq!(pitch_exhaust, 90.);
        assert_eq!(h_path_exhaust, 2.5);
    }

    #[rstest]
    fn test_positive_input_ventilation_position(
        energy_supply_connection: EnergySupplyConnection,
        ctrl_intermittent_mev: SetpointTimeControl,
    ) {
        let mechvent_piv = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.0,
            3.4,
            MechVentData::PositiveInputVentilation {
                h_path_intake: 3.0,
                orientation_intake: 180.0.into(),
                pitch_intake: 90.,
            },
            1.5,
            0.5,
            energy_supply_connection,
            250.0,
            0.0,
            3.,
            Some(ctrl_intermittent_mev.into()),
            None,
            None,
            1.0,
            None,
            None,
            Some(1.),
            None,
        )
        .unwrap();
        let MechVentData::PositiveInputVentilation {
            h_path_intake,
            orientation_intake,
            pitch_intake,
        } = mechvent_piv.vent_data
        else {
            panic!("PositiveInputVentilation type was expected but not found");
        };
        let z_intake = mechvent_piv.z_intake;
        assert_eq!(orientation_intake.angle(), 180.);
        assert_eq!(pitch_intake, 90.);
        assert_eq!(h_path_intake, 3.);
        assert_eq!(z_intake, Some(4.)); // 3 + 1
    }

    // skipping test re orientation_intake field as this invariant is enforced by type system here

    // test_missing_positions_error is redundant as presence of these fields is enforced by type system

    #[rstest]
    // In Python this tests calls 'calculate_required_outdoor_air_flow_rate' in the assertion,
    // we've implemented the 'new' function on MechanicalVentilation so that it sets
    // qv_oda_req_design by calling 'calculate_required_outdoor_air_flow_rate'
    fn test_calculate_required_outdoor_air_flow_rate(
        mechanical_ventilation: MechanicalVentilation,
    ) {
        let expected_result = 0.5;
        assert_relative_eq!(mechanical_ventilation.qv_oda_req_design, expected_result);
    }

    #[rstest]
    fn test_calc_req_oda_flow_rates_at_atds(mut mechanical_ventilation: MechanicalVentilation) {
        let (qv_sup_req, qv_eta_req) = mechanical_ventilation
            .calc_req_oda_flow_rates_at_atds()
            .unwrap();
        assert_relative_eq!(qv_sup_req, 0.5);
        assert_relative_eq!(qv_eta_req, -0.5);

        mechanical_ventilation.vent_data = MechVentData::IntermittentMev {
            h_path_exhaust: 2.0,
            orientation_exhaust: (0.).into(),
            pitch_exhaust: 90.,
        };
        let (qv_sup_req, qv_eta_req) = mechanical_ventilation
            .calc_req_oda_flow_rates_at_atds()
            .unwrap();
        assert_relative_eq!(qv_sup_req, 0.);
        assert_relative_eq!(qv_eta_req, -0.5);

        mechanical_ventilation.vent_data = MechVentData::PositiveInputVentilation {
            h_path_intake: 3.0,
            orientation_intake: (180.).into(),
            pitch_intake: 90.,
        };
        let (qv_sup_req, qv_eta_req) = mechanical_ventilation
            .calc_req_oda_flow_rates_at_atds()
            .unwrap();
        assert_relative_eq!(qv_sup_req, 0.5);
        assert_relative_eq!(qv_eta_req, 0.);
    }

    #[rstest]
    fn test_calc_mech_vent_air_flw_rates_req_to_supply_vent_zone(
        mechanical_ventilation: MechanicalVentilation,
        air_temps: Vec<f64>,
        mut simulation_time_iterator: SimulationTimeIterator,
    ) {
        let (qm_sup_dis_req, qm_eta_dis_req, qm_in_effective_heat_recovery_saving) =
            mechanical_ventilation
                .calc_mech_vent_air_flw_rates_req_to_supply_vent_zone(
                    4.135012577787589,
                    140.0.into(),
                    true,
                    VentilationShieldClass::Normal,
                    293.15,
                    celsius_to_kelvin(air_temps[0]).unwrap(),
                    1.7775065710163496,
                    simulation_time_iterator.next().unwrap(),
                )
                .unwrap();
        assert_relative_eq!(qm_sup_dis_req, 0.);
        assert_relative_eq!(qm_eta_dis_req, -0.602);
        assert_relative_eq!(qm_in_effective_heat_recovery_saving, 0.);
    }

    #[rstest]
    #[case(0.5)]
    #[should_panic(expected = "Error f_op_v is not between 0 and 1")]
    #[case(1.5)]
    fn test_f_op_v(
        mut mechanical_ventilation: MechanicalVentilation,
        simulation_time_iterator: SimulationTimeIterator,
        ctrl_intermittent_mev: SetpointTimeControl,
        #[case] setpoint: f64,
    ) {
        assert_relative_eq!(
            mechanical_ventilation
                .f_op_v(simulation_time_iterator.current_iteration())
                .unwrap(),
            1.
        );

        mechanical_ventilation.vent_data = MechVentData::IntermittentMev {
            h_path_exhaust: 2.,
            orientation_exhaust: 180.0.into(),
            pitch_exhaust: 90.,
        };
        mechanical_ventilation.ctrl_intermittent_mev = Some(
            ctrl_intermittent_mev
                .clone()
                .with_setpnt(Some(setpoint))
                .into(),
        );
        assert_eq!(
            mechanical_ventilation
                .f_op_v(simulation_time_iterator.current_iteration())
                .unwrap(),
            0.5
        );

        mechanical_ventilation.ctrl_intermittent_mev = Some(
            ctrl_intermittent_mev
                .clone()
                .with_setpnt(Some(setpoint))
                .into(),
        );
        mechanical_ventilation
            .f_op_v(simulation_time_iterator.current_iteration())
            .unwrap();
    }

    #[rstest]
    fn test_fans(
        energy_supply: EnergySupply,
        simulation_time_iterator: SimulationTimeIterator,
        ctrl_intermittent_mev: SetpointTimeControl,
    ) {
        let simtime = simulation_time_iterator.current_iteration();
        let energy_supply = Arc::new(RwLock::new(energy_supply));
        let energy_supply_connection =
            EnergySupply::connection(energy_supply.clone(), "mech_vent_fans").unwrap();

        let mvhr_vent_data = MechVentData::Mvhr {
            orientation_intake: 180.0.into(),
            pitch_intake: 90.,
            h_path_intake: 2.,
            h_path_exhaust: 2.,
            orientation_exhaust: 180.0.into(),
            pitch_exhaust: 90.,
        };

        let mut mechanical_ventilation = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.,
            3.4,
            mvhr_vent_data,
            1.5,
            50.,
            energy_supply_connection.clone(),
            250.,
            0.,
            3.,
            Some(ctrl_intermittent_mev.clone().with_setpnt(None).into()),
            Some(0.),
            Some(1.1),
            1.,
            None,
            None,
            None,
            None,
        )
        .unwrap();

        mechanical_ventilation.vent_data = MechVentData::CentralisedContinuousMev {
            h_path_exhaust: 2.,
            orientation_exhaust: 180.0.into(),
            pitch_exhaust: 90.,
        };
        assert_relative_eq!(
            mechanical_ventilation
                .fans(200., 2000., None, simtime)
                .unwrap(),
            0.
        );

        mechanical_ventilation.vent_data = mvhr_vent_data;

        assert_relative_eq!(
            mechanical_ventilation
                .fans(200., 2000., None, simtime)
                .unwrap(),
            1.0416666666666667,
        );

        let mechanical_ventilation = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.,
            3.4,
            MechVentData::PositiveInputVentilation {
                orientation_intake: 180.0.into(),
                pitch_intake: 90.,
                h_path_intake: 2.,
            },
            1.5,
            50.,
            energy_supply_connection,
            250.,
            0.,
            3.,
            Some(ctrl_intermittent_mev.with_setpnt(None).into()),
            Some(0.),
            Some(1.1),
            1.,
            None,
            None,
            Some(1.),
            None,
        )
        .unwrap();
        assert_relative_eq!(
            mechanical_ventilation
                .fans(200., 2000., None, simtime)
                .unwrap(),
            2.0833333333333335,
        );
    }

    #[rstest]
    fn test_calc_mech_vent_air_flw_rates_req_to_supply_vent_zone_extract_only(
        energy_supply: EnergySupply,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let simtime = simulation_time_iterator.current_iteration();
        let energy_supply = Arc::new(RwLock::new(energy_supply));
        let energy_supply_connection =
            EnergySupply::connection(energy_supply.clone(), "mech_vent_fans").unwrap();

        let mechanical_ventilation = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.,
            3.4,
            MechVentData::CentralisedContinuousMev {
                h_path_exhaust: 2.,
                orientation_exhaust: 180.0.into(),
                pitch_exhaust: 90.,
            }, // This is extract-only
            1.5,
            50.,
            energy_supply_connection,
            250.,
            0.,
            3.,
            None,
            Some(0.),
            None,
            1.,
            None,
            None,
            None,
            None,
        )
        .unwrap();

        // Test with positive delta_p_mech_vent (back pressure)
        let (qm_sup_dis_req, qm_eta_dis_req, qm_in_effective_heat_recovery_saving) =
            mechanical_ventilation
                .calc_mech_vent_air_flw_rates_req_to_supply_vent_zone(
                    4.135012577787589,
                    140.0.into(),
                    true,
                    VentilationShieldClass::Normal,
                    293.15,
                    celsius_to_kelvin(10.).unwrap(),
                    2.,
                    simtime,
                )
                .unwrap();

        // For extract-only systems, supply should be 0
        assert_eq!(qm_sup_dis_req, 0.);
        // Extract should be negative (air leaving)
        assert!(qm_eta_dis_req < 0.);
        assert_eq!(qm_in_effective_heat_recovery_saving, 0.);
    }

    #[rstest]
    fn test_calc_mech_vent_air_flw_rates_req_to_supply_vent_zone_supply_only(
        energy_supply_connection: EnergySupplyConnection,
    ) {
        // First, let's test with a valid extract-only system to ensure it works
        let mechvent = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.0,
            3.4,
            MechVentData::CentralisedContinuousMev {
                h_path_exhaust: 2.,
                orientation_exhaust: 180.0.into(),
                pitch_exhaust: 90.,
            },
            1.5,
            50.,
            energy_supply_connection,
            250.0,
            0.,
            3.,
            None,
            None,
            None,
            1.0,
            None,
            None,
            None,
            None,
        )
        .unwrap();

        let (qm_sup_dis_req, qm_eta_dis_req, qm_in_effective_heat_recovery_saving) = mechvent
            .calc_mech_vent_air_flw_rates_req_to_supply_vent_zone(
                4.135012577787589,
                140.0.into(),
                true,
                VentilationShieldClass::Normal,
                293.15,
                celsius_to_kelvin(10.).unwrap(),
                -1.0,
                Timestep {
                    index: 0,
                    time: 0.0,
                    step: 1.0,
                },
            )
            .unwrap();

        assert_relative_eq!(qm_sup_dis_req, 0., epsilon = 1e-6); // No supply for extract-only
        assert!(qm_eta_dis_req < 0.); // negative for extraction
                                      // no heat recovery
        assert_relative_eq!(qm_in_effective_heat_recovery_saving, 0., epsilon = 1e-6);

        // TODO (from Python): When PIV (Positive Input Ventilation) is implemented, add test coverage here
    }

    /// Test that correct total duct heat loss is returned when queried
    #[rstest]
    fn test_calc_internal_gains_ductwork_mvhr_inside(
        mechanical_ventilation: MechanicalVentilation,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let outside_temp = [20.0, 5.0];
        let inside_temp = [19.0, 19.5];
        for (t_idx, _) in simulation_time_iterator.enumerate() {
            assert_relative_eq!(
                mechanical_ventilation
                    .calc_internal_gains_ductwork(outside_temp[t_idx], inside_temp[t_idx]),
                [0.16822555555555557, -2.439270555555556,][t_idx],
                epsilon = 1e-6
            );
        }
    }

    /// Test that correct total duct heat loss is returned when queried
    #[rstest]
    fn test_calc_internal_gains_ductwork_mvhr_inside_equal_temps(
        mechanical_ventilation: MechanicalVentilation,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        let outside_temp = [20.0, -5.0];
        let inside_temp = [20.0, -5.0];
        for (t_idx, _) in simulation_time_iterator.enumerate() {
            assert_eq!(
                mechanical_ventilation
                    .calc_internal_gains_ductwork(outside_temp[t_idx], inside_temp[t_idx]),
                [0.0, 0.0][t_idx],
            );
        }
    }

    /// Test that correct total duct heat loss is returned when queried
    #[rstest]
    fn test_calc_internal_gains_ductwork_mvhr_outside(
        mut mechanical_ventilation: MechanicalVentilation,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        mechanical_ventilation
            .mvhr_location
            .replace(MVHRLocation::Outside);

        let outside_temp = [20.0, 5.0];
        let inside_temp = [19.0, 19.5];
        for (t_idx, _) in simulation_time_iterator.enumerate() {
            assert_relative_eq!(
                mechanical_ventilation
                    .calc_internal_gains_ductwork(outside_temp[t_idx], inside_temp[t_idx]),
                [0.16822555555555557, -2.439270555555556,][t_idx],
                epsilon = 1e-6
            );
        }
    }

    /// Test that correct total duct heat loss is returned when queried
    #[rstest]
    fn test_calc_internal_gains_ductwork_mvhr_outside_equal_temps(
        mut mechanical_ventilation: MechanicalVentilation,
        simulation_time_iterator: SimulationTimeIterator,
    ) {
        mechanical_ventilation
            .mvhr_location
            .replace(MVHRLocation::Outside);

        let outside_temp = [19.0, -4.0];
        let inside_temp = [19.0, -4.0];
        for (t_idx, _) in simulation_time_iterator.enumerate() {
            assert_eq!(
                mechanical_ventilation
                    .calc_internal_gains_ductwork(outside_temp[t_idx], inside_temp[t_idx]),
                [0.0, 0.0][t_idx],
            );
        }
    }

    /// Test that correct total duct heat loss is returned when queried
    #[rstest]
    fn test_calc_internal_gains_ductwork_not_mvhr(
        energy_supply_connection: EnergySupplyConnection,
        simulation_time_iterator: SimulationTimeIterator,
        ctrl_intermittent_mev: SetpointTimeControl,
    ) {
        let mechvent_mev = MechanicalVentilation::new(
            SupplyAirFlowRateControlType::Oda,
            SupplyAirTemperatureControlType::NoControl,
            1.0,
            3.4,
            MechVentData::CentralisedContinuousMev {
                h_path_exhaust: 2.5,
                orientation_exhaust: (90.0).into(),
                pitch_exhaust: 90.,
            },
            1.5,
            0.5,
            energy_supply_connection,
            250.0,
            0.,
            3.,
            Some(ctrl_intermittent_mev.into()),
            None,
            None,
            1.0,
            None,
            None,
            None,
            None,
        )
        .unwrap();

        let outside_temp = [20.0, 5.0];
        let inside_temp = [19.0, 19.5];
        for (t_idx, _) in simulation_time_iterator.enumerate() {
            assert_eq!(
                mechvent_mev.calc_internal_gains_ductwork(outside_temp[t_idx], inside_temp[t_idx]),
                [0.0, 0.0][t_idx],
            );
        }
    }

    mod infiltration_ventilation {
        use super::*;

        #[fixture]
        fn infiltration_ventilation(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
        ) -> InfiltrationVentilation {
            let ctrl = ctrl_that_is_on(&simulation_time_iterator);
            let windows = vec![create_window(Some(ctrl), 30.)];
            let vents = vec![Vent::new(1.5, 100., 20., 0.0.into(), 90., 30., 2.5)];
            let leaks = CompletedVentilationLeaks {
                ventilation_zone_height: 6.,
                test_pressure: 50.,
                test_result: 1.2,
                area_roof: 25.,
                area_facades: 85.,
                env_area: 220.,
                altitude: 30.,
            };
            let combustion_appliances_list = vec![combustion_appliances];
            let air_terminal_devices = Vec::<AirTerminalDevices>::new();
            let energy_supply = Arc::new(RwLock::new(energy_supply));
            let energy_supply_connection =
                EnergySupply::connection(energy_supply.clone(), "mech_vent_fans").unwrap();

            let mvhr_ductwork = {
                let duct_perimeter = 0.9;
                let internal_diameter = 0.25;
                let external_diameter = 0.27;
                let length = 0.4;
                let k_insulation = 0.02;
                let thickness_insulation = 0.022;
                let reflective = false;
                vec![
                    Ductwork::new(
                        DuctShape::Circular,
                        duct_perimeter.into(),
                        internal_diameter.into(),
                        external_diameter.into(),
                        length,
                        k_insulation,
                        thickness_insulation,
                        reflective,
                        DuctType::Exhaust,
                    )
                    .unwrap(),
                    Ductwork::new(
                        DuctShape::Circular,
                        duct_perimeter.into(),
                        internal_diameter.into(),
                        external_diameter.into(),
                        length,
                        k_insulation,
                        thickness_insulation,
                        reflective,
                        DuctType::Intake,
                    )
                    .unwrap(),
                ]
            };

            let mechanical_ventilation = MechanicalVentilation::new(
                SupplyAirFlowRateControlType::Oda,
                SupplyAirTemperatureControlType::NoControl,
                1.,
                3.4,
                MechVentData::Mvhr {
                    orientation_intake: 180.0.into(),
                    pitch_intake: 90.,
                    h_path_intake: 2.,
                    h_path_exhaust: 2.,
                    orientation_exhaust: 180.0.into(),
                    pitch_exhaust: 90.,
                },
                1.5,
                0.5,
                energy_supply_connection,
                250.,
                0.,
                3.,
                None,
                Some(0.75),
                None,
                1.,
                MVHRLocation::Inside.into(),
                mvhr_ductwork.into(),
                None,
                None,
            )
            .unwrap();
            let mechanical_ventilations = vec![Arc::new(mechanical_ventilation)];
            InfiltrationVentilation::new(
                true,
                VentilationShieldClass::Open,
                &TerrainClass::OpenField,
                20.0,
                windows,
                vents,
                leaks,
                combustion_appliances_list,
                air_terminal_devices,
                mechanical_ventilations,
                false,
                0.,
                250.,
                2.5,
                None,
                None,
                None,
            )
            .unwrap()
        }

        #[test]
        fn test_calculate_total_volume_air_flow_rate_in() {
            let qm_in = 0.5;
            let external_air_density = 1.;
            assert_relative_eq!(
                InfiltrationVentilation::calculate_total_volume_air_flow_rate_in(
                    qm_in,
                    external_air_density
                ),
                0.5
            );
        }

        #[test]
        fn test_calculate_total_volume_air_flow_rate_out() {
            let qm_out = 0.5;
            let zone_air_density = 1.;
            assert_relative_eq!(
                InfiltrationVentilation::calculate_total_volume_air_flow_rate_out(
                    qm_out,
                    zone_air_density
                ),
                0.5
            )
        }

        // Python has a make_leaks_object test here which isn't required for Rust

        #[rstest]
        #[case(5., true, vec![WindSeg2, WindSeg4, WindSeg2, WindSeg4, Roof10])]
        #[case(15., true, vec![WindSeg2, WindSeg4, WindSeg2, WindSeg4, Roof10_30])]
        #[case(40., true, vec![WindSeg2, WindSeg4, WindSeg2, WindSeg4, Roof30])]
        #[case(40., false, vec![WindSeg2, WindSeg4, WindSeg2, WindSeg4, Roof])]
        #[should_panic = "Average roof pitch was not expected to be greater than 60 degrees."]
        #[case(90., true, vec![WindSeg2, WindSeg4, Roof10])]
        fn test_make_leak_objects_roof_pitch(
            #[case] roof_pitch: f64,
            #[case] f_cross: bool,
            #[case] expected: Vec<FacadeDirection>,
        ) {
            let leaks = CompletedVentilationLeaks {
                ventilation_zone_height: 6.,
                test_pressure: 50.,
                test_result: 1.2,
                area_roof: 25.,
                area_facades: 85.,
                env_area: 220.,
                altitude: 30.,
            };

            let leak_vec =
                InfiltrationVentilation::make_leak_objects(leaks, roof_pitch, 2.5, f_cross);

            for (idx, leaks) in leak_vec.iter().enumerate() {
                assert_eq!(leaks.facade_direction, expected[idx]);
            }
        }

        // NOTE - Python has a commented out test here for test_calculate_qv_pdu
        // NOTE - Python has a commented out test here for test_implicit_formula_for_qv_pdu

        #[rstest]
        fn test_calculate_internal_reference_pressure(
            infiltration_ventilation: InfiltrationVentilation,
            wind_speeds: Vec<f64>,
            wind_directions: Vec<f64>,
            air_temps: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let initial_p_z_ref_guess = 0.;
            let temp_int_air = 20.;
            let r_v_arg = 1.;
            let r_w_arg = 0.5;
            assert_relative_eq!(
                infiltration_ventilation
                    .calculate_internal_reference_pressure(
                        initial_p_z_ref_guess,
                        wind_speeds[0],
                        wind_directions[0].into(),
                        temp_int_air,
                        air_temps[0],
                        r_v_arg,
                        Some(r_w_arg),
                        simulation_time_iterator.current_iteration()
                    )
                    .unwrap(),
                -2.6867182126476887,
                max_relative = EIGHT_DECIMAL_PLACES
            )
        }

        #[rstest]
        fn test_implicit_mass_balance_for_internal_reference_pressure_components(
            mut infiltration_ventilation: InfiltrationVentilation,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let simtime = simulation_time_iterator.current_iteration();
            infiltration_ventilation.detailed_output_heating_cooling = true;
            // Check results for positive qv_pdu
            let (qm_in, qm_out, qm_in_effective_heat_recovery_saving_total) =
                infiltration_ventilation
                    .implicit_mass_balance_for_internal_reference_pressure_components(
                        5.,
                        10.,
                        10.0.into(),
                        10.,
                        20.,
                        0.1,
                        Some(0.1),
                        Some(ReportingFlag::Min), // the Python passes in True here
                        simtime,
                    )
                    .unwrap();

            assert_relative_eq!(qm_in, 6122.312076917804);
            assert_relative_eq!(qm_out, -124.88921800171484);
            assert_relative_eq!(qm_in_effective_heat_recovery_saving_total, 0.);

            // Check results for negative qv_pdu
            let (qm_in, qm_out, qm_in_effective_heat_recovery_saving_total) =
                infiltration_ventilation
                    .implicit_mass_balance_for_internal_reference_pressure_components(
                        5.,
                        10.,
                        10.0.into(),
                        10.,
                        30.,
                        0.1,
                        Some(0.1),
                        Some(ReportingFlag::Min), // the Python passes in True here
                        simtime,
                    )
                    .unwrap();

            assert_relative_eq!(qm_in, 5868.872893431313);
            assert_relative_eq!(qm_out, -116.93900122005007);
            assert_relative_eq!(qm_in_effective_heat_recovery_saving_total, 0.);

            let expected_result1 = VentilationDetailedResult {
                timestep_index: 0,
                reporting_flag: ReportingFlag::Min,
                r_v_arg: 0.1,
                incoming_air_flow: 5084.976808071266,
                total_volume: 250.,
                air_changes_per_hour: 20.339907232285064,
                temp_interior_air: 10.,
                p_z_ref: 5.,
                qm_in_through_window_opening: 6054.243046861891,
                qm_out_through_window_opening: 0.,
                qm_in_through_vents: 18.072440880918208,
                qm_out_through_vents: 0.,
                qm_in_through_leaks: 49.99658917499436,
                qm_out_through_leaks: -124.26595718589283,
                qm_in_through_stopped_fans: 0.,
                qm_out_through_stopped_fans: 0.,
                qm_in_through_comb: 0.,
                qm_out_through_comb: 0.,
                qm_in_through_passive_hybrid_ducts: 0.,
                qm_out_through_passive_hybrid_ducts: 0.,
                qm_sup_to_vent_zone: 0.,
                qm_eta_from_vent_zone: -0.6232608158220024,
                qm_in_effective_heat_recovery_saving_total: 0.,
                qm_in: 6122.312076917804,
                qm_out: -124.88921800171484,
            };
            let expected_result2 = VentilationDetailedResult {
                timestep_index: 0,
                reporting_flag: ReportingFlag::Min,
                r_v_arg: 0.1,
                incoming_air_flow: 5040.758497440456,
                total_volume: 250.,
                air_changes_per_hour: 20.163033989761825,
                temp_interior_air: 10.,
                p_z_ref: 5.,
                qm_in_through_window_opening: 5801.731452675139,
                qm_out_through_window_opening: 0.,
                qm_in_through_vents: 17.318874814724566,
                qm_out_through_vents: 0.,
                qm_in_through_leaks: 49.822565941449234,
                qm_out_through_leaks: -116.31574040422807,
                qm_in_through_stopped_fans: 0.,
                qm_out_through_stopped_fans: 0.,
                qm_in_through_comb: 0.,
                qm_out_through_comb: 0.,
                qm_in_through_passive_hybrid_ducts: 0.,
                qm_out_through_passive_hybrid_ducts: 0.,
                qm_sup_to_vent_zone: 0.,
                qm_eta_from_vent_zone: -0.6232608158220024,
                qm_in_effective_heat_recovery_saving_total: 0.,
                qm_in: 5868.872893431313,
                qm_out: -116.93900122005007,
            };
            let results = infiltration_ventilation.output_vent_results();

            // Check detailed results
            assert_eq!(results.read().len(), 2);
            assert_eq!(results.read()[0].as_string_values().len(), 25);
            assert_eq!(results.read()[1].as_string_values().len(), 25);
            assert_eq!(results.read()[0], expected_result1);
            assert_eq!(results.read()[1], expected_result2);
        }

        #[rstest]
        fn test_implicit_mass_balance_for_internal_reference_pressure(
            infiltration_ventilation: InfiltrationVentilation,
            wind_speeds: Vec<f64>,
            wind_directions: Vec<f64>,
            air_temps: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let p_z_ref = 1.;
            let temp_int_air = 20.;
            let r_v_arg = 1.;
            let r_w_arg_min_max = 1.;
            assert_relative_eq!(
                infiltration_ventilation
                    .implicit_mass_balance_for_internal_reference_pressure(
                        p_z_ref,
                        wind_speeds[0],
                        wind_directions[0].into(),
                        temp_int_air,
                        air_temps[0],
                        r_v_arg,
                        Some(r_w_arg_min_max),
                        None,
                        simulation_time_iterator.current_iteration()
                    )
                    .unwrap(),
                -21661.08677188839,
            )
        }

        #[rstest]
        fn test_incoming_air_flow(
            infiltration_ventilation: InfiltrationVentilation,
            wind_speeds: Vec<f64>,
            wind_directions: Vec<f64>,
            air_temps: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let p_z_ref = 1.;
            let temp_int_air = 20.;
            let r_v_arg = 1.;
            let r_w_arg_min_max = 1.;

            assert_relative_eq!(
                infiltration_ventilation
                    .incoming_air_flow(
                        p_z_ref,
                        wind_speeds[0],
                        wind_directions[0].into(),
                        temp_int_air,
                        air_temps[0],
                        r_v_arg,
                        Some(r_w_arg_min_max),
                        ReportingFlag::Min.into(),
                        false.into(),
                        simulation_time_iterator.current_iteration()
                    )
                    .unwrap(),
                3.803220811152898,
            );

            assert_relative_eq!(
                infiltration_ventilation
                    .incoming_air_flow(
                        p_z_ref,
                        wind_speeds[0],
                        wind_directions[0].into(),
                        temp_int_air,
                        air_temps[0],
                        r_v_arg,
                        r_w_arg_min_max.into(),
                        ReportingFlag::Min.into(),
                        true.into(),
                        simulation_time_iterator.current_iteration()
                    )
                    .unwrap(),
                1.8180961038986165,
                epsilon = 1e-8
            );
        }

        #[rstest]
        fn test_find_r_v_arg_within_bounds(
            infiltration_ventilation: InfiltrationVentilation,
            air_temps: Vec<f64>,
            wind_directions: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            // Checking for ach_target = ach_max. Bounds sit inside the achievable ach
            //  band for the MVHR fixture (~0.98 vents closed to ~1.25 vents open) so the
            //  vent optimiser targets ach_max rather than returning fully closed.
            let ach_min = 1.0;
            let ach_max = 1.1;
            let temp_int_air = 20.;
            let initial_r_v_arg = 0.6;
            let expected_output = 0.33169274967841345;
            let actual_output = infiltration_ventilation
                .find_r_v_arg_within_bounds(
                    Some(ach_min),
                    Some(ach_max),
                    initial_r_v_arg,
                    20.,
                    wind_directions[0].into(),
                    temp_int_air,
                    air_temps[0],
                    Some(0.),
                    0.,
                    None,
                    simulation_time_iterator.current_iteration(),
                )
                .unwrap();
            assert_relative_eq!(
                actual_output,
                expected_output,
                max_relative = EIGHT_DECIMAL_PLACES
            );

            let ach_min = 1.18;
            let ach_max = 1.3;
            let temp_int_air = 20.;
            let initial_r_v_arg = 0.6;
            let expected_output = 0.638688600096638;
            let actual_output = infiltration_ventilation
                .find_r_v_arg_within_bounds(
                    Some(ach_min),
                    Some(ach_max),
                    initial_r_v_arg,
                    20.,
                    wind_directions[0].into(),
                    temp_int_air,
                    air_temps[0],
                    Some(0.),
                    0.,
                    None,
                    simulation_time_iterator.current_iteration(),
                )
                .unwrap();
            assert_relative_eq!(
                actual_output,
                expected_output,
                max_relative = EIGHT_DECIMAL_PLACES
            );
        }

        #[rstest]
        #[should_panic = "ach_min must be less than ach_max"]
        fn test_find_r_v_arg_within_bounds_min_over_max(
            infiltration_ventilation: InfiltrationVentilation,
            air_temps: Vec<f64>,
            wind_directions: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            infiltration_ventilation
                .find_r_v_arg_within_bounds(
                    Some(1.4),
                    Some(1.),
                    0.4,
                    20.,
                    wind_directions[0].into(),
                    20.,
                    air_temps[0],
                    Some(0.),
                    0.,
                    None,
                    simulation_time_iterator.current_iteration(),
                )
                .unwrap();
        }

        #[rstest]
        fn test_find_r_v_arg_within_bounds_below_min_vents(
            infiltration_ventilation: InfiltrationVentilation,
            air_temps: Vec<f64>,
            wind_directions: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            assert_relative_eq!(
                infiltration_ventilation
                    .find_r_v_arg_within_bounds(
                        Some(1.2),
                        Some(20.),
                        0.6,
                        20.,
                        wind_directions[0].into(),
                        20.,
                        air_temps[0],
                        Some(0.),
                        0.,
                        None,
                        simulation_time_iterator.current_iteration(),
                    )
                    .unwrap(),
                0.7347415340190098,
                max_relative = EIGHT_DECIMAL_PLACES
            );
        }

        #[rstest]
        fn test_find_r_v_arg_within_bounds_below_min(
            infiltration_ventilation: InfiltrationVentilation,
            air_temps: Vec<f64>,
            wind_directions: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            assert_relative_eq!(
                infiltration_ventilation
                    .find_r_v_arg_within_bounds(
                        Some(10.),
                        Some(20.),
                        0.6,
                        20.,
                        wind_directions[0].into(),
                        20.,
                        air_temps[0],
                        Some(0.),
                        0.,
                        None,
                        simulation_time_iterator.current_iteration(),
                    )
                    .unwrap(),
                1.,
            );
        }

        #[rstest]
        fn test_find_r_v_arg_within_bounds_above_max(
            infiltration_ventilation: InfiltrationVentilation,
            air_temps: Vec<f64>,
            wind_directions: Vec<f64>,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            assert_relative_eq!(
                infiltration_ventilation
                    .find_r_v_arg_within_bounds(
                        Some(0.1),
                        Some(0.2),
                        0.4,
                        20.,
                        wind_directions[0].into(),
                        20.,
                        air_temps[0],
                        Some(0.),
                        0.,
                        None,
                        simulation_time_iterator.current_iteration(),
                    )
                    .unwrap(),
                0.,
            );
        }

        #[fixture]
        fn infiltration_ventilation_with_patched_ach_fn(
            mut infiltration_ventilation: InfiltrationVentilation,
        ) -> InfiltrationVentilation {
            infiltration_ventilation
                .set_calc_air_changes_fn(|_, _, _, _, _, _, _, _, _, _| Ok(2.0));
            infiltration_ventilation
        }

        #[rstest]
        fn test_ach_within_bounds(
            infiltration_ventilation_with_patched_ach_fn: InfiltrationVentilation,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let result = infiltration_ventilation_with_patched_ach_fn
                .find_r_v_arg_within_bounds(
                    Some(1.5),
                    Some(2.5),
                    0.5,
                    5.0,
                    90.0.into(),
                    20.0,
                    10.0,
                    Some(1.0),
                    0.5,
                    None,
                    simulation_time_iterator.current_iteration(),
                )
                .unwrap();
            assert_eq!(result, 0.5);
        }

        #[rstest]
        fn test_no_ach_target(
            infiltration_ventilation_with_patched_ach_fn: InfiltrationVentilation,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let result = infiltration_ventilation_with_patched_ach_fn
                .find_r_v_arg_within_bounds(
                    None,
                    None,
                    0.5,
                    5.0,
                    90.0.into(),
                    20.0,
                    10.0,
                    Some(1.0),
                    0.5,
                    None,
                    simulation_time_iterator.current_iteration(),
                )
                .unwrap();
            assert_eq!(result, 0.5);
        }

        #[rstest]
        fn test_calc_internal_gains_ductwork(
            infiltration_ventilation: InfiltrationVentilation,
            simulation_time_iterator: SimulationTimeIterator,
        ) {
            let outside_temp = [21.0, 15.0];
            let inside_temp = [19.75, 19.25];
            for (t_idx, _) in simulation_time_iterator.enumerate() {
                assert_relative_eq!(
                    infiltration_ventilation
                        .calc_internal_gains_ductwork(outside_temp[t_idx], inside_temp[t_idx]),
                    [0.21028194444444445, -0.7149586111111111,][t_idx],
                    epsilon = 1e-8
                );
            }
        }

        // Test infiltration adjustment for lower facade leaks when vents open during test.

        // The adjustment is applied only to lower facade leaks (where air bricks
        // are located) and is scaled so the overall dwelling-wide effect matches
        // the target 11.3% reduction from the BRE Airex ECO4 trial.

        // Test infiltration adjustment for lower facade leaks when vents open during test.
        // The adjustment is applied only to lower facade leaks (where air bricks
        // are located) and is scaled so the overall dwelling-wide effect matches
        // the target 11.3% reduction from the BRE Airex ECO4 trial.
        // Control returning 0.0 (fully closed) at t=0

        fn create_infiltration_ventilation_with_smart_air_brick(
            simulation_time_iterator: &SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
            smart_air_brick: Option<Arc<SetpointTimeControl>>,
            vents_open_during_airtightness_test: Option<bool>,
        ) -> InfiltrationVentilation {
            let leaks = CompletedVentilationLeaks {
                ventilation_zone_height: 6.,
                test_pressure: 50.,
                test_result: 1.2,
                area_roof: 25.,
                area_facades: 85.,
                env_area: 220.,
                altitude: 30.,
            };

            create_infiltration_ventilation_with_smart_air_brick_with_leaks(
                simulation_time_iterator,
                combustion_appliances,
                energy_supply,
                smart_air_brick,
                vents_open_during_airtightness_test,
                leaks,
            )
        }

        fn create_infiltration_ventilation_with_smart_air_brick_with_leaks(
            simulation_time_iterator: &SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
            smart_air_brick: Option<Arc<SetpointTimeControl>>,
            vents_open_during_airtightness_test: Option<bool>,
            leaks: CompletedVentilationLeaks,
        ) -> InfiltrationVentilation {
            create_infiltration_ventilation_with_smart_air_brick_with_leaks_result(
                simulation_time_iterator,
                combustion_appliances,
                energy_supply,
                smart_air_brick,
                vents_open_during_airtightness_test,
                leaks,
            )
            .unwrap()
        }

        fn create_infiltration_ventilation_with_smart_air_brick_with_leaks_result(
            simulation_time_iterator: &SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
            smart_air_brick: Option<Arc<SetpointTimeControl>>,
            vents_open_during_airtightness_test: Option<bool>,
            leaks: CompletedVentilationLeaks,
        ) -> anyhow::Result<InfiltrationVentilation> {
            let ctrl = ctrl_that_is_on(simulation_time_iterator);
            let windows = vec![create_window(Some(ctrl), 30.)];
            let vents = vec![Vent::new(1.5, 100., 20., 0.0.into(), 90., 30., 2.5)];
            let combustion_appliances_list = vec![combustion_appliances];
            let air_terminal_devices = Vec::<AirTerminalDevices>::new();
            let energy_supply = Arc::new(RwLock::new(energy_supply));
            let energy_supply_connection =
                EnergySupply::connection(energy_supply.clone(), "mech_vent_fans").unwrap();

            let mvhr_ductwork = {
                let duct_perimeter = 0.9;
                let internal_diameter = 0.25;
                let external_diameter = 0.27;
                let length = 0.4;
                let k_insulation = 0.02;
                let thickness_insulation = 0.022;
                let reflective = false;
                vec![
                    Ductwork::new(
                        DuctShape::Circular,
                        duct_perimeter.into(),
                        internal_diameter.into(),
                        external_diameter.into(),
                        length,
                        k_insulation,
                        thickness_insulation,
                        reflective,
                        DuctType::Exhaust,
                    )
                    .unwrap(),
                    Ductwork::new(
                        DuctShape::Circular,
                        duct_perimeter.into(),
                        internal_diameter.into(),
                        external_diameter.into(),
                        length,
                        k_insulation,
                        thickness_insulation,
                        reflective,
                        DuctType::Intake,
                    )
                    .unwrap(),
                ]
            };

            let mechanical_ventilation = MechanicalVentilation::new(
                SupplyAirFlowRateControlType::Oda,
                SupplyAirTemperatureControlType::NoControl,
                1.,
                3.4,
                MechVentData::Mvhr {
                    orientation_intake: 180.0.into(),
                    pitch_intake: 90.,
                    h_path_intake: 2.,
                    h_path_exhaust: 2.,
                    orientation_exhaust: 180.0.into(),
                    pitch_exhaust: 90.,
                },
                1.5,
                0.5,
                energy_supply_connection,
                250.,
                0.,
                3.,
                None,
                Some(0.75),
                None,
                1.,
                MVHRLocation::Inside.into(),
                mvhr_ductwork.into(),
                None,
                None,
            )
            .unwrap();
            let mechanical_ventilations = vec![Arc::new(mechanical_ventilation)];
            InfiltrationVentilation::new(
                true,
                VentilationShieldClass::Open,
                &TerrainClass::OpenField,
                20.0,
                windows,
                vents,
                leaks,
                combustion_appliances_list,
                air_terminal_devices,
                mechanical_ventilations,
                false,
                0.,
                250.,
                2.5,
                smart_air_brick,
                vents_open_during_airtightness_test,
                None,
            )
        }

        #[rstest]
        fn test_lower_facade_infiltration_adjustment_vents_open_during_test(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
        ) {
            let schedule = vec![Some(0.0)]
                .into_iter()
                .chain(std::iter::repeat_n(Some(1.0), 8759))
                .collect::<Vec<Option<f64>>>();
            let start_day = 0;
            let time_series_step = 1.;
            let timestep = 1.;
            let control = SetpointTimeControl::new(
                schedule,
                start_day,
                time_series_step,
                None,
                None,
                timestep,
                None,
            )
            .into();

            let infiltration_ventilation_with_patched_smart_air_brick_vents_open =
                create_infiltration_ventilation_with_smart_air_brick(
                    &simulation_time_iterator,
                    combustion_appliances,
                    energy_supply,
                    Some(control),
                    Some(true),
                );

            let expected = 1.
                - infiltration_ventilation_with_patched_smart_air_brick_vents_open
                    .infiltration_reduction_lower;

            let adjustment = infiltration_ventilation_with_patched_smart_air_brick_vents_open
                .calculate_lower_facade_infiltration_adjustment(
                    simulation_time_iterator.current_iteration(),
                );

            assert_relative_eq!(adjustment, expected, epsilon = 1e-6);
        }

        #[rstest]
        fn test_lower_facade_infiltration_adjustment_no_setpoint(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
        ) {
            let schedule = vec![None]
                .into_iter()
                .chain(std::iter::repeat_n(Some(1.0), 8759))
                .collect::<Vec<Option<f64>>>();
            let start_day = 0;
            let time_series_step = 1.;
            let timestep = 1.;
            let control = SetpointTimeControl::new(
                schedule,
                start_day,
                time_series_step,
                None,
                None,
                timestep,
                None,
            )
            .into();
            let infiltration_ventilation_with_patched_smart_air_brick_no_setpoint =
                create_infiltration_ventilation_with_smart_air_brick(
                    &simulation_time_iterator,
                    combustion_appliances,
                    energy_supply,
                    Some(control),
                    Some(true),
                );

            let expected = 1.0;
            let adjustment = infiltration_ventilation_with_patched_smart_air_brick_no_setpoint
                .calculate_lower_facade_infiltration_adjustment(
                    simulation_time_iterator.current_iteration(),
                );

            assert_relative_eq!(adjustment, expected, epsilon = 1e-6);
        }

        #[rstest]
        #[ignore = "correct during migration to 1.0.0a10"]
        fn test_lower_facade_infiltration_adjustment_vents_closed_during_test(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
            energy_supply: EnergySupply,
        ) {
            let schedule = vec![Some(1.0)]
                .into_iter()
                .chain(std::iter::repeat_n(Some(0.0), 8759))
                .collect::<Vec<Option<f64>>>();
            let start_day = 0;
            let time_series_step = 1.;
            let timestep = 1.;
            let control = SetpointTimeControl::new(
                schedule,
                start_day,
                time_series_step,
                None,
                None,
                timestep,
                None,
            )
            .into();
            let vents_open = false;
            let infiltration_ventilation_with_patched_smart_air_brick_vents_closed =
                create_infiltration_ventilation_with_smart_air_brick(
                    &simulation_time_iterator,
                    combustion_appliances,
                    energy_supply,
                    Some(control),
                    Some(vents_open),
                );

            // Closing the vents reduces whole-dwelling leakage by 0.139, so opening
            // them from the tested-closed state increases it by 0.139 / 0.861 =
            // 0.16144. Lower facade fraction = 0.5 * 85.0 / 110.0 = 0.38636, and
            // at t=0 (fully open): adjustment = 1.0 + 0.16144 / 0.38636
            let expected = 1.41784518685523;
            let adjustment = infiltration_ventilation_with_patched_smart_air_brick_vents_closed
                .calculate_lower_facade_infiltration_adjustment(
                    simulation_time_iterator.current_iteration(),
                );
            assert_relative_eq!(adjustment, expected, epsilon = 1e-6);
        }

        #[rstest]
        #[ignore = "work in progress 1.0.0a10"]
        fn test_lower_facade_infiltration_adjustment_vents_closed_during_test_whole_dwelling(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
        ) {
            let schedule = vec![Some(1.0)]
                .into_iter()
                .chain(std::iter::repeat_n(Some(0.0), 8759))
                .collect::<Vec<Option<f64>>>();
            let start_day = 0;
            let time_series_step = 1.;
            let timestep = 1.;

            // Two geometries: the fixture (facades 85, roof 25) and a roof-dominated
            // single-storey dwelling (facades 100, roof 200).
            for (area_facades, area_roof) in [(85., 25.), (100., 200.)] {
                let leaks = CompletedVentilationLeaks {
                    ventilation_zone_height: 6.,
                    test_pressure: 50.,
                    test_result: 1.2,
                    area_roof,
                    area_facades,
                    env_area: 220.,
                    altitude: 30.,
                };

                let control = SetpointTimeControl::new(
                    schedule.clone(),
                    start_day,
                    time_series_step,
                    None,
                    None,
                    timestep,
                    None,
                );

                let infiltration_ventilation =
                    create_infiltration_ventilation_with_smart_air_brick_with_leaks(
                        &simulation_time_iterator,
                        combustion_appliances,
                        create_energy_supply(&simulation_time_iterator),
                        Some(control.into()),
                        Some(false),
                        leaks,
                    );

                let adjustment = infiltration_ventilation
                    .calculate_lower_facade_infiltration_adjustment(
                        simulation_time_iterator.current_iteration(),
                    );

                // Lower facade leaks carry fraction_lower of total leakage; the
                // rest is unchanged. 1 / (1 - 0.139) = 1.16144
                let fraction_lower = 0.5 * area_facades / (area_facades + area_roof);
                let whole_dwelling = (1.0 - fraction_lower) + fraction_lower * adjustment;

                assert_relative_eq!(whole_dwelling, 1.1614401858304297, epsilon = 1e-6);
            }
        }

        #[rstest]
        fn test_smart_air_brick_reduction_exceeding_lower_facade_share_raises(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
        ) {
            let schedule = vec![Some(1.0)]
                .into_iter()
                .chain(std::iter::repeat_n(Some(0.0), 8759))
                .collect::<Vec<Option<f64>>>();
            let start_day = 0;
            let time_series_step = 1.;
            let timestep = 1.;

            let control = SetpointTimeControl::new(
                schedule.clone(),
                start_day,
                time_series_step,
                None,
                None,
                timestep,
                None,
            );

            // A lower facade share of leakage at or below the whole-dwelling reduction
            // (roof area more than about 2.6 times facade area) cannot be represented.

            // fraction_lower = 0.5 * 100 / 800 = 0.0625 < 0.139
            let leaks = CompletedVentilationLeaks {
                ventilation_zone_height: 6.,
                test_pressure: 50.,
                test_result: 1.2,
                area_roof: 700.,
                area_facades: 100.,
                env_area: 220.,
                altitude: 30.,
            };

            let vents_open = true;
            let result = create_infiltration_ventilation_with_smart_air_brick_with_leaks_result(
                &simulation_time_iterator,
                combustion_appliances,
                create_energy_supply(&simulation_time_iterator),
                Some(control.into()),
                Some(vents_open),
                leaks,
            );

            assert!(result.is_err());
        }

        #[rstest]
        #[ignore = "work in progress 1.0.0a10"]
        fn test_smart_air_brick_reduction_exceeding_lower_facade_share_allowed_when_tested_closed(
            simulation_time_iterator: SimulationTimeIterator,
            combustion_appliances: CombustionAppliances,
        ) {
            // A tested-closed dwelling is accepted at any lower facade share.
            // The same geometry is rejected when the test was done with the vents open, in
            // test_smart_air_brick_reduction_exceeding_lower_facade_share_raises. Opening the
            // vents adds leakage rather than taking it away, so the multiplier stays positive
            // and finite however small the lower facade share is.

            let schedule = vec![Some(1.0)]
                .into_iter()
                .chain(std::iter::repeat_n(Some(0.0), 8759))
                .collect::<Vec<Option<f64>>>();
            let start_day = 0;
            let time_series_step = 1.;
            let timestep = 1.;

            let control = SetpointTimeControl::new(
                schedule.clone(),
                start_day,
                time_series_step,
                None,
                None,
                timestep,
                None,
            );

            // A lower facade share of leakage at or below the whole-dwelling reduction
            // (roof area more than about 2.6 times facade area) cannot be represented.

            // fraction_lower = 0.5 * 100 / 800 = 0.0625 < 0.139
            let leaks = CompletedVentilationLeaks {
                ventilation_zone_height: 6.,
                test_pressure: 50.,
                test_result: 1.2,
                area_roof: 700.,
                area_facades: 100.,
                env_area: 220.,
                altitude: 30.,
            };

            let vents_open = false;
            let result = create_infiltration_ventilation_with_smart_air_brick_with_leaks_result(
                &simulation_time_iterator,
                combustion_appliances,
                create_energy_supply(&simulation_time_iterator),
                Some(control.into()),
                Some(vents_open),
                leaks,
            );

            assert!(result.is_ok());
            let infiltration_ventilation = result.unwrap();

            // At t=0 (fully open): adjustment = 1.0 + (0.139 / 0.861) / 0.0625
            let adjustment = infiltration_ventilation
                .calculate_lower_facade_infiltration_adjustment(
                    simulation_time_iterator.current_iteration(),
                );

            assert_relative_eq!(adjustment, 3.5830429732868646, epsilon = 1e-6);
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_by_category_and_diameter() {
            // Test the fitted flow at 20 Pa in each direction, for every fan archetype
            // Expected values are C * 20 ** n l/s converted to m3/h (* 3600 / 1000), with the
            // coefficients for the fan's back-draught protection and diameter, and the sign
            // following the pressure difference.

            let expected_flows = vec![
                (
                    BackDraughtProtection::InternalDamper,
                    ExtractFanDiameter::Diameter100mm,
                    (-6.416750634122365, 5.535442448303561),
                ),
                (
                    BackDraughtProtection::ExternalTerminal,
                    ExtractFanDiameter::Diameter100mm,
                    (-39.093016923755286, 5.595911104926941),
                ),
                (
                    BackDraughtProtection::None,
                    ExtractFanDiameter::Diameter100mm,
                    (-36.22739843838265, 36.22739843838265),
                ),
                (
                    BackDraughtProtection::InternalDamper,
                    ExtractFanDiameter::Diameter150mm,
                    (-45.27377892913485, 19.25753162071571),
                ),
                (
                    BackDraughtProtection::ExternalTerminal,
                    ExtractFanDiameter::Diameter150mm,
                    (-137.17039867186259, 20.05445998666636),
                ),
            ];

            for flow in expected_flows {
                let (back_draught_protection, diameter, (expected_outward, expected_inward)) = flow;
                let leakage =
                    StoppedFanLeakage::new(back_draught_protection, diameter, 0.0).unwrap();

                assert_relative_eq!(
                    leakage.calculate_volume_flow_rate(-20.0, 1.0),
                    expected_outward,
                    epsilon = 1e-8
                );
                assert_relative_eq!(
                    leakage.calculate_volume_flow_rate(20.0, 1.0),
                    expected_inward,
                    epsilon = 1e-8
                );
            }
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_check_valve_asymmetry() {
            // Test that a back-draught damper passes far less air inward than outward
            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter100mm,
                0.0,
            )
            .unwrap();

            let flow_outward = leakage.calculate_volume_flow_rate(-20.0, 1.0);
            let flow_inward = leakage.calculate_volume_flow_rate(20.0, 1.0);

            // 39.09 m3/h out against 5.60 m3/h in at the same 20 Pa
            assert_relative_eq!(
                flow_outward.abs() / flow_inward,
                6.985996773489788,
                epsilon = 1e-8
            );
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_scaled_by_fraction_stopped() {
            // Test that the flow is averaged over the whole time step
            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter100mm,
                0.0,
            )
            .unwrap();

            // A quarter of -39.093016923755286 m3/h, the fan being stopped for a quarter
            // of the time step
            assert_relative_eq!(
                leakage.calculate_volume_flow_rate(-20.0, 0.25),
                -9.773254230938822,
                epsilon = 1e-8
            );
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_no_pressure_difference() {
            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::None,
                ExtractFanDiameter::Diameter100mm,
                0.0,
            )
            .unwrap();

            assert_eq!(leakage.calculate_volume_flow_rate(0.0, 1.0), 0.0);
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_continuous_at_the_fitted_limit() {
            // Test that the flow is unchanged at the top of the fitted range
            // The turbulent continuation is anchored there, so the fitted law and the
            // continuation must agree at 30 Pa and the flow must not step.

            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter150mm,
                0.0,
            )
            .unwrap();

            // Outward, so the internal pressure is the higher and delta_p is negative.
            let at_limit = leakage.calculate_volume_flow_rate(-30.0, 1.0);
            let just_above = leakage.calculate_volume_flow_rate(-30.000001, 1.0);

            // 1.69 * 30**1.04 = 58.0889 l/s outward, so -209.1199 m3/h.

            let expected = -209.1199;
            assert!((at_limit - expected).abs() < 1e-4);
            assert!((just_above - at_limit).abs() < 1e-4);
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_turbulent_above_the_fitted_limit() {
            // Test that flow above the fitted range follows the turbulent exponent.

            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter150mm,
                0.0,
            )
            .unwrap();

            let at_limit = leakage.calculate_volume_flow_rate(-30.0, 1.0);
            let quadrupled = leakage.calculate_volume_flow_rate(-120.0, 1.0);

            assert_relative_eq!(quadrupled, 2.0 * at_limit, epsilon = 1e-4);
            // The fitted exponent of 1.04 would have given nearly four times the flow
            assert!(quadrupled.abs() < (3.0 * at_limit).abs());
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_inward_keeps_its_fitted_exponent() {
            // Test that inward flow is not continued at the turbulent exponent.

            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter150mm,
                0.0,
            )
            .unwrap();

            let inward = leakage.calculate_volume_flow_rate(120.0, 1.0);
            let expected = 55.6874;
            assert!((inward - expected).abs() < 1e-4);
        }

        #[rstest]
        fn test_calculate_volume_flow_rate_stays_below_the_open_aperture() {
            // Test that the flow never exceeds what the fan's own aperture could pass.
            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter150mm,
                0.0,
            )
            .unwrap();

            let area = std::f64::consts::PI * (0.150 / 2.0f64).powf(2.0);

            for delta_p in [30.0, 50.0, 100.0, 200.0] {
                let open_aperture_m3_per_h =
                    0.67 * area * (2.0 * delta_p / p_a_ref()).sqrt() * 3600.0;
                let flow = leakage.calculate_volume_flow_rate(-delta_p, 1.0).abs();
                assert!(
                    flow < open_aperture_m3_per_h,
                    "Flow {} should be less than open aperture {}",
                    flow,
                    open_aperture_m3_per_h
                );
            }
        }

        #[rstest]
        fn test_calculate_flow_from_internal_p_outward() {
            let delta_p = -20.0;
            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter100mm,
                0.0,
            )
            .unwrap();

            let (qm_in, qm_out) = leakage.calculate_flow_from_internal_p(
                delta_p,
                1.0,
                celsius_to_kelvin(5.0).unwrap(),
                celsius_to_kelvin(20.0).unwrap(),
            );

            assert_eq!(qm_in, 0.);

            // -39.093016923755286 m3/h at the density of air leaving the zone at 20°C,
            // 1.204 * 293.15 / 293.15 kg/m3
            assert_relative_eq!(qm_out, -47.06799237620136, epsilon = 1e-8);
        }

        #[rstest]
        fn test_calculate_flow_from_internal_p_inward() {
            let delta_p = 20.0;
            let leakage = StoppedFanLeakage::new(
                BackDraughtProtection::ExternalTerminal,
                ExtractFanDiameter::Diameter100mm,
                0.0,
            )
            .unwrap();

            let (qm_in, qm_out) = leakage.calculate_flow_from_internal_p(
                delta_p,
                1.0,
                celsius_to_kelvin(5.0).unwrap(),
                celsius_to_kelvin(20.0).unwrap(),
            );

            assert_relative_eq!(qm_in, 7.1008138553041045, epsilon = 1e-8);
            assert_eq!(qm_out, 0.);
        }
    }
}
