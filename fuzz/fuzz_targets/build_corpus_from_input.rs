#![no_main]

use arbitrary::Arbitrary;
use home_energy_model::corpus::Corpus;
use home_energy_model::input::Input;
use libfuzzer_sys::fuzz_target;
use serde::Serialize;
use std::fmt::Debug;
use std::sync::Arc;

fuzz_target!(|input: DebugAsJson<Input>| {
    let _ = Corpus::from_inputs(Arc::new(input.0), None, None, &Default::default());
});

#[derive(Arbitrary)]
struct DebugAsJson<T: Debug + Serialize + for<'a> Arbitrary<'a>>(T);

impl<T: Debug + Serialize + for<'a> Arbitrary<'a>> Debug for DebugAsJson<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "JSON: {}",
            serde_json::to_string_pretty(&self.0).map_err(|_| std::fmt::Error)?
        )
    }
}
