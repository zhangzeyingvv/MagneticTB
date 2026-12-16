// Numerical candidates have a distinct wire type. Exact decoders see no bare
// coefficient/matrix fields; only explicitly numerical consumers may unwrap.
fn numerical_scalar_payload(context: &Arc<CyclotomicContext>, value: &Value) -> ExactResult<Value> {
    let element = element_from_json(context, value)?;
    let matrix = ExactMatrix::new(Arc::clone(context), 1, 1, vec![element])?;
    let decimal = magnetictb_linear_algebra::numerical::decimal_snapshot(&matrix)?;
    let (re, im) = &decimal.decimal_entries()[0];
    Ok(
        json!({"kind":"approximate_cyclotomic_snapshot","source":"NumericalReconstruction",
        "precision":50,"exact_verified":false,"real":re,"imaginary":im,"snapshot":value}),
    )
}

fn mark_numerical_payload(context: &Arc<CyclotomicContext>, value: &mut Value) -> ExactResult<()> {
    if let Some(record) = value.as_object_mut() {
        if record.contains_key("rows")
            && record.contains_key("columns")
            && record.contains_key("entries")
        {
            let matrix = matrix_from_json(context, &Value::Object(record.clone()))?;
            let decimal = magnetictb_linear_algebra::numerical::decimal_snapshot(&matrix)?;
            let entries = matrix
                .entries()
                .iter()
                .zip(decimal.decimal_entries())
                .map(|(entry, (re, im))| {
                    json!({
                        "kind":"approximate_cyclotomic_snapshot","source":"NumericalReconstruction",
                        "precision":50,"exact_verified":false,"real":re,"imaginary":im,
                        "snapshot":element_to_json(entry)
                    })
                })
                .collect::<Vec<_>>();
            *value = json!({"kind":"approximate_matrix","source":"NumericalReconstruction",
                "precision":50,"exact_verified":false,"rows":matrix.rows(),"columns":matrix.columns(),"entries":entries});
        } else {
            for (key, entry) in record.iter_mut() {
                if key == "coefficient" {
                    *entry = numerical_scalar_payload(context, entry)?;
                } else {
                    mark_numerical_payload(context, entry)?;
                }
            }
        }
    } else if let Some(values) = value.as_array_mut() {
        for entry in values {
            mark_numerical_payload(context, entry)?;
        }
    }
    Ok(())
}

fn numerical_provenance_base() -> Value {
    json!({"kind":"numerical_reconstruction_provenance","validation_level":"Numerical",
        "exact_verified":false,"numerical_verified":true,"working_precision":50,
        "verification_precision":70,"initial_working_binary_bits":192,"verification_binary_bits":256,
        "working_precision_schedule_bits":magnetictb_linear_algebra::numerical::WORK_PRECISION_SCHEDULE,
        "effective_precision_guard":"1e-30","actual_working_precision_location":"constraint diagnostics / source provenance",
        "tolerance":"1e-25","algebraic_recognition":false,
        "kernel_algorithm":"IterativeSVD","svd_implementation":"FullRightOneSidedJacobi",
        "basis_normalization":"ColumnPivotedHouseholderQR",
        "svd_relative_column_correlation_tolerances":["1e-40","1e-60"],"svd_max_sweeps":64,
        "warning":magnetictb_linear_algebra::numerical::NUMERICAL_WARNING})
}

fn mark_numerical_hamiltonian(
    context: &Arc<CyclotomicContext>,
    hamiltonian: &mut Value,
    provenance: Value,
) -> ExactResult<()> {
    mark_numerical_payload(context, &mut hamiltonian["terms"])?;
    mark_numerical_payload(context, &mut hamiltonian["matrix_entries"])?;
    hamiltonian["schema"] = json!("magnetictb.numerical_hamiltonian.v1");
    hamiltonian["numerical_provenance"] = provenance;
    hamiltonian["exact_verified"] = json!(false);
    hamiltonian["numerical_verified"] = json!(true);
    hamiltonian["covariance_verified"] = Value::Null;
    hamiltonian["validation_level"] = json!("Numerical");
    Ok(())
}

fn unwrap_numerical_payload(value: &mut Value) -> ExactResult<()> {
    if let Some(record) = value.as_object_mut() {
        let kind = record
            .get("kind")
            .and_then(Value::as_str)
            .unwrap_or("")
            .to_owned();
        if matches!(
            kind.as_str(),
            "approximate_matrix" | "approximate_cyclotomic_snapshot"
        ) {
            if record.get("source").and_then(Value::as_str) != Some("NumericalReconstruction")
                || record.get("exact_verified") != Some(&json!(false))
                || record.get("precision") != Some(&json!(50))
            {
                return Err(ExactError::new(
                    "InvalidNumericalProvenance",
                    "candidate provenance is missing or incompatible",
                ));
            }
            if kind == "approximate_cyclotomic_snapshot" {
                *value = required(record, "snapshot")?.clone();
                return Ok(());
            }
            record.remove("kind");
            record.remove("source");
            record.remove("precision");
            record.remove("exact_verified");
        }
        for entry in record.values_mut() {
            unwrap_numerical_payload(entry)?;
        }
    } else if let Some(array) = value.as_array_mut() {
        for entry in array {
            unwrap_numerical_payload(entry)?;
        }
    }
    Ok(())
}

fn numerical_hamiltonian_carrier(value: &Value) -> ExactResult<Value> {
    let record = object(value)?;
    if record.get("schema").and_then(Value::as_str) != Some("magnetictb.numerical_hamiltonian.v1")
        || record.get("exact_verified") != Some(&json!(false))
        || record.get("numerical_verified") != Some(&json!(true))
        || record.get("validation_level").and_then(Value::as_str) != Some("Numerical")
    {
        return Err(ExactError::new(
            "InvalidNumericalProvenance",
            "not a validated numerical Hamiltonian",
        ));
    }
    let provenance = object(required(record, "numerical_provenance")?)?;
    if provenance.get("exact_verified") != Some(&json!(false))
        || provenance.get("numerical_verified") != Some(&json!(true))
    {
        return Err(ExactError::new(
            "InvalidNumericalProvenance",
            "numerical verification metadata is missing",
        ));
    }
    let mut carrier = value.clone();
    unwrap_numerical_payload(&mut carrier["terms"])?;
    unwrap_numerical_payload(&mut carrier["matrix_entries"])?;
    carrier["schema"] = json!("magnetictb.symbolic_hamiltonian.v1");
    Ok(carrier)
}

fn numerical_symbolic_operation(
    request: &serde_json::Map<String, Value>,
    operation: &str,
) -> ExactResult<Option<Value>> {
    let keys: &[&str] = if operation == "combine_symbolic_hamiltonians" {
        &["left", "right"]
    } else {
        &["hamiltonian"]
    };
    let is_numeric = |v: &Value| {
        v.get("schema").and_then(Value::as_str) == Some("magnetictb.numerical_hamiltonian.v1")
    };
    if !keys
        .iter()
        .any(|key| request.get(*key).is_some_and(is_numeric))
    {
        return Ok(None);
    }
    if !keys
        .iter()
        .all(|key| request.get(*key).is_some_and(is_numeric))
    {
        return Err(ExactError::new(
            "IncompatibleHamiltonian",
            "exact and numerical Hamiltonians cannot be combined implicitly",
        ));
    }
    let first = required(request, keys[0])?;
    let context = context_from_json(required(object(first)?, "field_context")?, 128)?;
    let mut provenance = numerical_provenance_base();
    provenance["sources"] = json!(
        keys.iter()
            .map(|key| request[*key]["numerical_provenance"].clone())
            .collect::<Vec<_>>()
    );
    let mut carrier = request.clone();
    for key in keys {
        carrier.insert(
            (*key).to_owned(),
            numerical_hamiltonian_carrier(required(request, key)?)?,
        );
    }
    let mut result = match operation {
        "combine_symbolic_hamiltonians" => combine_symbolic_hamiltonians(&carrier)?,
        "cartesian_symbolic_hamiltonian" => cartesian_symbolic_hamiltonian(&carrier)?,
        "evaluate_symbolic_hamiltonian" => {
            let mut value = evaluate_symbolic_hamiltonian(&carrier)?;
            value["numerical_provenance"] = provenance;
            value["exact_verified"] = json!(false);
            return Ok(Some(value));
        }
        _ => {
            return Err(ExactError::new(
                "ApproximateResultNotExact",
                "this endpoint requires an exact Hamiltonian",
            ));
        }
    };
    mark_numerical_hamiltonian(&context, &mut result, provenance)?;
    Ok(Some(result))
}
