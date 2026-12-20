fn orbital_polynomial(
    context: &Arc<CyclotomicContext>,
    label: &str,
) -> SymmetryResult<(Polynomial, Option<usize>)> {
    let minus_one = scalar(context, -1)?;
    let two = scalar(context, 2)?;
    let imaginary = Element::root_of_unity(context, 4, 1)?;
    let x = variable(context, 0)?;
    let y = variable(context, 1)?;
    let z = variable(context, 2)?;
    let x2 = polynomial_multiply(&x, &x)?;
    let y2 = polynomial_multiply(&y, &y)?;
    let z2 = polynomial_multiply(&z, &z)?;
    let polynomial = match label {
        "s" => constant(context, 1)?,
        "px" => x,
        "py" => y,
        "pz" => z,
        "px+ipy" | "px-ipy" => {
            let phase = if label == "px+ipy" {
                imaginary
            } else {
                imaginary.negate()?
            };
            let circular = polynomial_add(&x, &polynomial_scale(&y, &phase)?)?;
            polynomial_scale(&circular, &root_sum(context, 8)?.inverse()?)?
        }
        "dx2-y2" => polynomial_add(&x2, &polynomial_scale(&y2, &minus_one)?)?,
        "dz2" => {
            let axial = polynomial_add(
                &polynomial_scale(&z2, &two)?,
                &polynomial_scale(&polynomial_add(&x2, &y2)?, &minus_one)?,
            )?;
            polynomial_scale(&axial, &root_sum(context, 12)?.inverse()?)?
        }
        "dxy" => polynomial_scale(&polynomial_multiply(&x, &y)?, &two)?,
        "dyz" => polynomial_scale(&polynomial_multiply(&y, &z)?, &two)?,
        "dxz" => polynomial_scale(&polynomial_multiply(&x, &z)?, &two)?,
        _ => {
            let (orbital, spin) = split_spin_label(label).ok_or_else(|| {
                basis_error(
                    "UnknownBasisFunction",
                    format!("basis label {label:?} is not in the MagneticTB catalog"),
                )
            })?;
            // Spin labels (including ptest3/4) inherit the normalized orbital exactly once.
            let (polynomial, _) = orbital_polynomial(context, orbital)?;
            return Ok((polynomial, Some(spin)));
        }
    };
    Ok((polynomial, None))
}
fn split_spin_label(label: &str) -> Option<(&str, usize)> {
    match label {
        "sup" => Some(("s", 0)),
        "sdn" => Some(("s", 1)),
        "pxup" => Some(("px", 0)),
        "pxdn" => Some(("px", 1)),
        "pyup" => Some(("py", 0)),
        "pydn" => Some(("py", 1)),
        "pzup" => Some(("pz", 0)),
        "pzdn" => Some(("pz", 1)),
        "px+ipy up" => Some(("px+ipy", 0)),
        "px+ipy dn" | "ptest3" => Some(("px+ipy", 1)),
        "px-ipy up" | "ptest4" => Some(("px-ipy", 0)),
        "px-ipy dn" => Some(("px-ipy", 1)),
        "dx2-y2up" => Some(("dx2-y2", 0)),
        "dx2-y2dn" => Some(("dx2-y2", 1)),
        "dz2up" => Some(("dz2", 0)),
        "dz2dn" => Some(("dz2", 1)),
        "dxyup" => Some(("dxy", 0)),
        "dxydn" => Some(("dxy", 1)),
        "dyzup" => Some(("dyz", 0)),
        "dyzdn" => Some(("dyz", 1)),
        "dxzup" => Some(("dxz", 0)),
        "dxzdn" => Some(("dxz", 1)),
        _ => None,
    }
}

fn catalog_basis(
    context: &Arc<CyclotomicContext>,
    labels: &[String],
) -> SymmetryResult<(Vec<BasisFunction>, bool)> {
    if labels.is_empty() {
        return Err(basis_error(
            "InvalidFunctionBasis",
            "basis must contain at least one ordered function",
        ));
    }
    let resolved = labels
        .iter()
        .map(|label| orbital_polynomial(context, label))
        .collect::<SymmetryResult<Vec<_>>>()?;
    let spinor = resolved[0].1.is_some();
    if resolved.iter().any(|entry| entry.1.is_some() != spinor) {
        return Err(basis_error(
            "InvalidFunctionBasis",
            "scalar and spinor basis functions cannot be mixed",
        ));
    }
    let basis = resolved
        .into_iter()
        .map(|(polynomial, spin)| {
            if let Some(component) = spin {
                let mut value = vec![Polynomial::new(), Polynomial::new()];
                value[component] = polynomial;
                value
            } else {
                vec![polynomial]
            }
        })
        .collect();
    Ok((basis, spinor))
}

#[cfg(test)]
#[test]
fn normalized_spin_labels_and_ptest_aliases_have_exact_catalog_coefficients() {
    let context = cyclotomic_nullspace::make_context(24, 128).unwrap();
    let one = Element::one(&context).unwrap();
    let i = Element::root_of_unity(&context, 4, 1).unwrap();
    // Multiply the actual coefficients back by the angular norm so an
    // extra factor on the historical ptest spinors cannot go unnoticed.
    for (label, spin, sign) in [
        ("px+ipy up", 0, 1),
        ("px+ipy dn", 1, 1),
        ("px-ipy up", 0, -1),
        ("px-ipy dn", 1, -1),
        ("ptest3", 1, 1),
        ("ptest4", 0, -1),
    ] {
        let (p, component) = orbital_polynomial(&context, label).unwrap();
        assert_eq!(component, Some(spin));
        let scaled = polynomial_scale(&p, &root_sum(&context, 8).unwrap()).unwrap();
        assert_eq!(scaled.len(), 2);
        assert_eq!(scaled[&[1, 0, 0]], one);
        assert_eq!(
            scaled[&[0, 1, 0]],
            i.scale(&Rational::from_i64(sign)).unwrap()
        );
    }
    for (label, spin) in [("dz2up", 0), ("dz2dn", 1)] {
        let (p, component) = orbital_polynomial(&context, label).unwrap();
        assert_eq!(component, Some(spin));
        let scaled = polynomial_scale(&p, &root_sum(&context, 12).unwrap()).unwrap();
        assert_eq!(scaled.len(), 3);
        assert_eq!(scaled[&[2, 0, 0]], one.negate().unwrap());
        assert_eq!(scaled[&[0, 2, 0]], one.negate().unwrap());
        assert_eq!(scaled[&[0, 0, 2]], scalar(&context, 2).unwrap());
    }
}
