use crate::input::{ThermalBridging as ThermalBridgingInput, ThermalBridgingDetails};
use arcstr::ArcStr;
use indexmap::IndexMap;

#[derive(Debug, PartialEq)]
pub enum ThermalBridging {
    Number(f64),
    Bridges(IndexMap<ArcStr, ThermalBridge>),
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub enum ThermalBridge {
    Linear {
        linear_thermal_transmittance: f64,
        length: f64,
    },
    Point {
        heat_transfer_coefficient: f64,
    },
}

impl ThermalBridge {
    pub fn heat_trans_coeff(&self) -> f64 {
        match *self {
            ThermalBridge::Linear {
                linear_thermal_transmittance: t,
                length: l,
            } => t * l,
            ThermalBridge::Point {
                heat_transfer_coefficient: h,
            } => h,
        }
    }
}

impl From<ThermalBridgingInput> for ThermalBridging {
    fn from(input: ThermalBridgingInput) -> Self {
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
            ThermalBridgingInput::Number(num) => ThermalBridging::Number(num),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_ulps_eq;
    use pretty_assertions::assert_eq;
    use rstest::*;
    use serde_json::json;

    #[rstest]
    pub fn should_convert_serde_json_value_into_thermal_bridging() {
        assert_eq!(
            ThermalBridging::from(
                serde_json::from_value::<ThermalBridgingInput>(json!(2.4)).unwrap()
            ),
            ThermalBridging::Number(2.4)
        );
        assert_eq!(
            ThermalBridging::from(
                serde_json::from_value::<ThermalBridgingInput>(json!({
                    "TB1": {
                        "type": "ThermalBridgeLinear",
                        "linear_thermal_transmittance": 1.0,
                        "length": 3.0
                    },
                    "TB2": {
                        "type": "ThermalBridgeLinear",
                        "linear_thermal_transmittance": 0.1,
                        "length": 2.0
                    },
                    "TB3": {
                        "type": "ThermalBridgePoint",
                        "heat_transfer_coeff": 2.0
                    }
                }))
                .unwrap()
            ),
            ThermalBridging::Bridges(IndexMap::from([
                (
                    "TB1".into(),
                    ThermalBridge::Linear {
                        linear_thermal_transmittance: 1.0,
                        length: 3.0
                    }
                ),
                (
                    "TB2".into(),
                    ThermalBridge::Linear {
                        linear_thermal_transmittance: 0.1,
                        length: 2.0
                    }
                ),
                (
                    "TB3".into(),
                    ThermalBridge::Point {
                        heat_transfer_coefficient: 2.0
                    }
                )
            ]))
        );
    }

    #[rstest]
    pub fn should_have_correct_heat_transfer_coefficient_for_thermal_bridge() {
        assert_eq!(
            ThermalBridge::Linear {
                linear_thermal_transmittance: 1.2,
                length: 4.0,
            }
            .heat_trans_coeff(),
            4.8
        );
        assert_eq!(
            ThermalBridge::Point {
                heat_transfer_coefficient: 6.7
            }
            .heat_trans_coeff(),
            6.7
        );
    }

    #[rstest]
    pub fn test_heat_trans_coeff_for_linear() {
        let tb = ThermalBridge::Linear {
            linear_thermal_transmittance: 0.28,
            length: 5.0,
        };
        assert_ulps_eq!(tb.heat_trans_coeff(), 1.4);
    }

    #[rstest]
    pub fn test_heat_trans_coeff_for_point() {
        let tb = ThermalBridge::Point {
            heat_transfer_coefficient: 1.4,
        };
        assert_ulps_eq!(tb.heat_trans_coeff(), 1.4);
    }
}
