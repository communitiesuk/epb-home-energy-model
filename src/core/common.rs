// location for defining common traits and enums defined across submodules

use crate::core::heating_systems::storage_tank::HotWaterStorageTank;
use crate::core::heating_systems::wwhrs::WwhrsInstantaneous;
use crate::core::simulation_time::Timestep;
use crate::core::water_heat_demand::cold_water_source::ColdWaterSource;
use parking_lot::Mutex;
#[cfg(test)]
use parking_lot::RwLock;
#[cfg(test)]
use smallvec::smallvec;
use smallvec::SmallVec;
use std::sync::Arc;

pub trait WaterSupplyBehaviour: Clone {
    fn get_temp_cold_water(
        &self,
        volume_needed: f64,
        simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures>;

    fn draw_off_water(
        &self,
        volume_needed: f64,
        simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures>;

    fn ultimate_cold_water_source(&self) -> Self {
        self.clone()
    }
}

#[derive(Clone, Debug)]
pub enum WaterSupply {
    ColdWaterSource(Arc<ColdWaterSource>),
    Wwhrs(Arc<Mutex<WwhrsInstantaneous>>),
    Preheated(HotWaterStorageTank),
    #[cfg(test)]
    Mock(MockWaterSupply),
    #[cfg(test)]
    VaryingTemp(VaryingTempWaterSupply),
}

impl From<&Arc<ColdWaterSource>> for WaterSupply {
    fn from(cold_water_source: &Arc<ColdWaterSource>) -> Self {
        WaterSupply::ColdWaterSource(cold_water_source.clone())
    }
}

impl From<ColdWaterSource> for WaterSupply {
    fn from(cold_water_source: ColdWaterSource) -> Self {
        WaterSupply::ColdWaterSource(Arc::new(cold_water_source))
    }
}

impl From<&Arc<Mutex<WwhrsInstantaneous>>> for WaterSupply {
    fn from(wwhrs: &Arc<Mutex<WwhrsInstantaneous>>) -> Self {
        WaterSupply::Wwhrs(wwhrs.clone())
    }
}

impl From<&HotWaterStorageTank> for WaterSupply {
    fn from(storage_tank: &HotWaterStorageTank) -> Self {
        WaterSupply::Preheated(storage_tank.clone())
    }
}

pub(crate) type WaterTemperatures = SmallVec<[(f64, f64); 4]>;

impl WaterSupplyBehaviour for WaterSupply {
    fn get_temp_cold_water(
        &self,
        volume_needed: f64,
        simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures> {
        match self {
            WaterSupply::ColdWaterSource(cold_water_source) => {
                Ok(cold_water_source.get_temp_cold_water(volume_needed, simtime))
            }
            WaterSupply::Wwhrs(wwhrs) => {
                Ok(wwhrs.lock().get_temp_cold_water(volume_needed, simtime))
            }
            WaterSupply::Preheated(storage_tank) => match storage_tank {
                HotWaterStorageTank::StorageTank(rw_lock) => {
                    rw_lock.read().get_temp_cold_water(volume_needed, simtime)
                }
                HotWaterStorageTank::SmartHotWaterTank(rw_lock) => {
                    rw_lock.read().get_temp_cold_water(volume_needed, simtime)
                }
                #[cfg(test)]
                HotWaterStorageTank::Mock(_source) => Ok(Default::default()),
            },
            #[cfg(test)]
            WaterSupply::Mock(mock) => mock.get_temp_cold_water(volume_needed, simtime),
            #[cfg(test)]
            WaterSupply::VaryingTemp(varying_temp) => {
                varying_temp.get_temp_cold_water(volume_needed, simtime)
            }
        }
    }

    fn draw_off_water(
        &self,
        volume_needed: f64,
        simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures> {
        match self {
            WaterSupply::ColdWaterSource(cold_water_source) => {
                Ok(cold_water_source.draw_off_water(volume_needed, simtime))
            }
            WaterSupply::Wwhrs(wwhrs) => Ok(wwhrs.lock().draw_off_water(volume_needed, simtime)),
            WaterSupply::Preheated(storage_tank) => match storage_tank {
                HotWaterStorageTank::StorageTank(rw_lock) => {
                    rw_lock.read().draw_off_water(volume_needed, simtime)
                }
                HotWaterStorageTank::SmartHotWaterTank(rw_lock) => {
                    rw_lock.read().draw_off_water(volume_needed, simtime)
                }
                #[cfg(test)]
                HotWaterStorageTank::Mock(_source) => Ok(Default::default()),
            },
            #[cfg(test)]
            WaterSupply::Mock(mock) => mock.draw_off_water(volume_needed, simtime),
            #[cfg(test)]
            WaterSupply::VaryingTemp(varying_temp) => {
                varying_temp.draw_off_water(volume_needed, simtime)
            }
        }
    }

    fn ultimate_cold_water_source(&self) -> Self {
        match self {
            WaterSupply::Preheated(tank) => tank.ultimate_cold_water_source(),
            _ => self.clone(),
        }
    }
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MockWaterSupply {
    temperature: f64,
}

#[cfg(test)]
impl MockWaterSupply {
    pub(crate) fn new(temperature: f64) -> Self {
        Self { temperature }
    }
}

#[cfg(test)]
impl WaterSupplyBehaviour for MockWaterSupply {
    fn get_temp_cold_water(
        &self,
        volume_needed: f64,
        _simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures> {
        Ok(smallvec![(self.temperature, volume_needed)])
    }

    fn draw_off_water(
        &self,
        volume_needed: f64,
        simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures> {
        self.get_temp_cold_water(volume_needed, simtime)
    }
}

#[cfg(test)]
impl Default for MockWaterSupply {
    fn default() -> Self {
        Self { temperature: 10. }
    }
}
#[cfg(test)]
#[derive(Default, Clone, Debug)]
pub struct VaryingTempWaterSupply {
    volumes_passed_to_draw_off_hot_water: Arc<RwLock<Vec<f64>>>,
}

#[cfg(test)]
impl VaryingTempWaterSupply {
    pub fn new(volumes_container: Arc<RwLock<Vec<f64>>>) -> Self {
        Self {
            volumes_passed_to_draw_off_hot_water: volumes_container,
        }
    }

    pub fn register_call_to_draw_off_water(&self, volume: f64) {
        self.volumes_passed_to_draw_off_hot_water
            .write()
            .push(volume);
    }

    pub fn volumes_passed_to_draw_off_water(&self) -> Vec<f64> {
        self.volumes_passed_to_draw_off_hot_water.read().clone()
    }
    pub fn clear_volumes(&self) {
        self.volumes_passed_to_draw_off_hot_water.write().clear();
    }
}

#[cfg(test)]
// Set up cold feed to return different temperatures based on volume
// Simulates drawing from a stratified tank or mixed sources
fn varying_temp_by_volume(volume_needed: f64) -> WaterTemperatures {
    let volume = volume_needed;

    if volume <= 10. {
        // Small volume - warm water from top of tank
        smallvec![(15.0, volume)]
    } else if volume <= 30. {
        // Medium volume - mix of warm and cold
        let warm_portion = 10.;
        let cold_portion = volume - 10.;
        smallvec![(15.0, warm_portion), (8.0, cold_portion)]
    } else {
        // Large volume - mostly cold water
        smallvec![(15.0, 10.), (8.0, 20.), (5.0, volume - 30.)]
    }
}
#[cfg(test)]
impl WaterSupplyBehaviour for VaryingTempWaterSupply {
    fn get_temp_cold_water(
        &self,
        volume_needed: f64,
        _simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures> {
        Ok(varying_temp_by_volume(volume_needed))
    }

    fn draw_off_water(
        &self,
        volume_needed: f64,
        _simtime: Timestep,
    ) -> anyhow::Result<WaterTemperatures> {
        self.register_call_to_draw_off_water(volume_needed);
        Ok(varying_temp_by_volume(volume_needed))
    }
}

#[cfg(test)]
/// A test helper is needed to ergonomically create a smallvec with the right size of array backing
pub fn water_temperatures(temps: &[(f64, f64)]) -> WaterTemperatures {
    let mut water_temperatures = WaterTemperatures::new();
    for (temp, volume) in temps {
        water_temperatures.push((*temp, *volume));
    }
    water_temperatures
}
