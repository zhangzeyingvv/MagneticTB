// Genuine one-sided complex Jacobi SVD: rotate A directly, not A^H A.
// All scalar arithmetic is astro-float at the caller's fixed precision.
const MAX_SVD_SWEEPS: usize = 64;

struct FullRightSvd {
    transformed: Matrix, // A * V, with sorted columns; U_j = transformed_j / sigma_j
    right: Matrix,       // complete n x n V, including a rectangular right kernel
    singular_values: Vec<BigFloat>,
    sweeps: usize,
}

impl FullRightSvd {
    fn quality(
        &self,
        input: &Matrix,
        rank: usize,
        a: &mut Arithmetic,
    ) -> ExactResult<BTreeMap<String, String>> {
        let right_error = self.right.orthogonality_error(a)?;
        a.guard_error("SVDRightOrthogonality", &right_error)?;
        let left_error = self.left_columns(rank, a)?.orthogonality_error(a)?;
        a.guard_error("SVDLeftOrthogonality", &left_error)?;
        let reconstruction = a.relative_error(
            input
                .multiply(&self.right, a)?
                .difference_norm(&self.transformed, a)?,
            &input.norm(a.p)?,
        )?;
        a.guard_error("SVDReconstruction", &reconstruction)?;
        Ok(BTreeMap::from([
            ("right_orthogonality_error".into(), a.decimal(&right_error)?),
            ("left_orthogonality_error".into(), a.decimal(&left_error)?),
            (
                "relative_reconstruction_error".into(),
                a.decimal(&reconstruction)?,
            ),
            ("arithmetic_bits".into(), a.p.to_string()),
        ]))
    }
    fn rank(&self, cutoff: &BigFloat) -> usize {
        self.singular_values
            .iter()
            .filter(|s| s.cmp(cutoff).is_some_and(|c| c > 0))
            .count()
    }
    fn left_columns(&self, count: usize, a: &Arithmetic) -> ExactResult<Matrix> {
        if count > self.transformed.rows || count > self.transformed.cols {
            return Err(failed("IncompleteLeftSingularBasis"));
        }
        let mut u = Matrix::zero(self.transformed.rows, count, a.p);
        for c in 0..count {
            if self.singular_values[c].is_zero() {
                return Err(failed("ReconstructionLostRank"));
            }
            let inverse =
                finite(BigFloat::from_word(1, a.p).div(&self.singular_values[c], a.p, RM))?;
            for r in 0..u.rows {
                u.data[r * count + c] = self.transformed.at(r, c).scale(&inverse, a.p);
            }
        }
        Ok(u)
    }
}

impl Matrix {
    fn columns(&self, start: usize, end: usize) -> Self {
        Self {
            rows: self.rows,
            cols: end - start,
            data: (0..self.rows)
                .flat_map(|r| (start..end).map(move |c| self.at(r, c).clone()))
                .collect(),
        }
    }
    fn column_norm2(&self, c: usize, start: usize, p: usize) -> BigFloat {
        (start..self.rows).fold(BigFloat::new(p), |sum, r| {
            sum.add(&self.at(r, c).norm2(p), p, RM)
        })
    }
    fn rotate_columns(
        &mut self,
        x: usize,
        y: usize,
        cosine: &BigFloat,
        sine_phase: &Complex,
        p: usize,
    ) {
        let sine_conjugate = sine_phase.conjugate();
        for r in 0..self.rows {
            let left = self.at(r, x).clone();
            let right = self.at(r, y).clone();
            self.data[r * self.cols + x] =
                left.scale(cosine, p).sub(&right.mul(&sine_conjugate, p), p);
            self.data[r * self.cols + y] = left.mul(sine_phase, p).add(&right.scale(cosine, p), p);
        }
    }

    fn full_right_svd(&self, a: &mut Arithmetic) -> ExactResult<FullRightSvd> {
        self.full_right_svd_with_limit(a, MAX_SVD_SWEEPS)
    }

    // Keep the rotations and full-V accumulation together for mathematical audit.
    #[allow(clippy::too_many_lines)]
    fn full_right_svd_with_limit(
        &self,
        a: &mut Arithmetic,
        max_sweeps: usize,
    ) -> ExactResult<FullRightSvd> {
        a.check()?;
        let scale = self.norm(a.p)?;
        let mut v = Self::identity(self.cols, a.p);
        if scale.is_zero() {
            return Ok(FullRightSvd {
                transformed: self.clone(),
                right: v,
                singular_values: vec![BigFloat::new(a.p); self.cols],
                sweeps: 0,
            });
        }
        let reciprocal = finite(BigFloat::from_word(1, a.p).div(&scale, a.p, RM))?;
        let mut work = Self {
            rows: self.rows,
            cols: self.cols,
            data: self
                .data
                .iter()
                .map(|x| x.scale(&reciprocal, a.p))
                .collect(),
        };
        // Convergence is deliberately stricter than the 1e-25 rank cutoff.
        // A fixed roundoff floor handles collapsed columns without modifying A.
        let epsilon = BigFloat::parse(
            if a.p == WORK_BITS { "1e-40" } else { "1e-60" },
            Radix::Dec,
            a.p,
            RM,
            &mut a.constants,
        );
        let floor2 = epsilon.mul(&epsilon, a.p, RM);
        let one = BigFloat::from_word(1, a.p);
        let two = BigFloat::from_word(2, a.p);
        let mut completed = None;
        for sweep in 0..max_sweeps {
            let mut rotations = 0;
            for x in 0..self.cols {
                a.check()?;
                for y in x + 1..self.cols {
                    let alpha = finite(work.column_norm2(x, 0, a.p))?;
                    let beta = finite(work.column_norm2(y, 0, a.p))?;
                    if alpha.cmp(&floor2).is_some_and(|c| c <= 0)
                        || beta.cmp(&floor2).is_some_and(|c| c <= 0)
                    {
                        continue;
                    }
                    let gamma = (0..self.rows).fold(Complex::zero(a.p), |sum, r| {
                        sum.add(&work.at(r, x).conjugate().mul(work.at(r, y), a.p), a.p)
                    });
                    let magnitude = finite(gamma.norm2(a.p).sqrt(a.p, RM))?;
                    let threshold = alpha
                        .mul(&beta, a.p, RM)
                        .sqrt(a.p, RM)
                        .mul(&epsilon, a.p, RM);
                    if magnitude.cmp(&threshold).is_some_and(|c| c <= 0) {
                        continue;
                    }
                    let zeta = finite(beta.sub(&alpha, a.p, RM).div(
                        &two.mul(&magnitude, a.p, RM),
                        a.p,
                        RM,
                    ))?;
                    let denominator = zeta.abs().add(
                        &one.add(&zeta.mul(&zeta, a.p, RM), a.p, RM).sqrt(a.p, RM),
                        a.p,
                        RM,
                    );
                    let mut tangent = one.div(&denominator, a.p, RM);
                    if zeta.cmp(&BigFloat::new(a.p)).is_some_and(|c| c < 0) {
                        tangent = tangent.neg();
                    }
                    let cosine = finite(
                        one.div(
                            &one.add(&tangent.mul(&tangent, a.p, RM), a.p, RM)
                                .sqrt(a.p, RM),
                            a.p,
                            RM,
                        ),
                    )?;
                    let sine = cosine.mul(&tangent, a.p, RM);
                    let phase = gamma.scale(&one.div(&magnitude, a.p, RM), a.p);
                    let sine_phase = phase.scale(&sine, a.p);
                    work.rotate_columns(x, y, &cosine, &sine_phase, a.p);
                    v.rotate_columns(x, y, &cosine, &sine_phase, a.p);
                    rotations += 1;
                }
            }
            if rotations == 0 {
                completed = Some(sweep + 1);
                break;
            }
        }
        let sweeps = completed
            .ok_or_else(|| failed(&format!("SVDNotConverged: {max_sweeps} cyclic sweeps")))?;
        let values = (0..self.cols)
            .map(|c| {
                finite(
                    work.column_norm2(c, 0, a.p)
                        .sqrt(a.p, RM)
                        .mul(&scale, a.p, RM),
                )
            })
            .collect::<ExactResult<Vec<_>>>()?;
        let mut order: Vec<_> = (0..self.cols).collect();
        order.sort_by(|&x, &y| {
            values[y]
                .cmp(&values[x])
                .expect("finite singular values")
                .cmp(&0)
                .then(x.cmp(&y))
        });
        let sorted = |m: &Self| Self {
            rows: m.rows,
            cols: m.cols,
            data: (0..m.rows)
                .flat_map(|r| order.iter().map(move |&c| m.at(r, c).clone()))
                .collect(),
        };
        let mut transformed = sorted(&work);
        for element in &mut transformed.data {
            *element = element.scale(&scale, a.p);
        }
        let right = sorted(&v);
        let singular_values = order.iter().map(|&index| values[index].clone()).collect();
        a.check()?;
        Ok(FullRightSvd {
            transformed,
            right,
            singular_values,
            sweeps,
        })
    }

    /// Householder CPQR M P = Q R, followed by R11 X = R and undoing P.
    /// Input is B^H; output row basis C therefore represents candidate columns C^H.
    // The factorization, triangular solve, and permutation share one checked scope.
    #[allow(clippy::too_many_lines)]
    fn pivoted_qr_rows(
        &self,
        a: &mut Arithmetic,
    ) -> ExactResult<(Self, Vec<usize>, BTreeMap<String, String>)> {
        if self.rows > self.cols {
            return Err(failed("QRNormalizationShape"));
        }
        let mut r = self.clone();
        let mut q = Self::identity(self.rows, a.p);
        let mut permutation: Vec<_> = (0..self.cols).collect();
        let one = BigFloat::from_word(1, a.p);
        let two = BigFloat::from_word(2, a.p);
        let original_norm = self.norm(a.p)?;
        let diagonal_cutoff = original_norm.mul(&a.tolerance, a.p, RM);
        let mut min_relative_diagonal = one.clone();
        for pivot in 0..self.rows {
            a.check()?;
            let mut selected = pivot;
            let mut largest = BigFloat::new(a.p);
            for c in pivot..self.cols {
                let norm = finite(r.column_norm2(c, pivot, a.p))?;
                if norm
                    .cmp(&largest)
                    .is_some_and(|v| v > 0 || (v == 0 && permutation[c] < permutation[selected]))
                {
                    largest = norm;
                    selected = c;
                }
            }
            if largest.is_zero() {
                return Err(failed("QRNormalizationLostRank"));
            }
            permutation.swap(pivot, selected);
            for row in 0..self.rows {
                r.data
                    .swap(row * self.cols + pivot, row * self.cols + selected);
            }
            let norm = largest.sqrt(a.p, RM);
            if norm.cmp(&diagonal_cutoff).is_none_or(|c| c <= 0) {
                return Err(failed("QRNormalizationLostRank: scaled diagonal cutoff"));
            }
            let relative_diagonal = finite(norm.div(&original_norm, a.p, RM))?;
            if relative_diagonal
                .cmp(&min_relative_diagonal)
                .is_some_and(|c| c < 0)
            {
                min_relative_diagonal = relative_diagonal;
            }
            a.guard_error(
                "QRDiagonalResolution",
                &finite(a.roundoff.div(&min_relative_diagonal, a.p, RM))?,
            )?;
            let first = r.at(pivot, pivot).clone();
            let first_norm = first.norm2(a.p).sqrt(a.p, RM);
            let phase = if first_norm.is_zero() {
                Complex::one(a.p)
            } else {
                first.scale(&one.div(&first_norm, a.p, RM), a.p)
            };
            let alpha = phase.scale(&norm.neg(), a.p);
            let mut vector = (pivot..self.rows)
                .map(|row| r.at(row, pivot).clone())
                .collect::<Vec<_>>();
            vector[0] = vector[0].sub(&alpha, a.p);
            let vector_norm = vector
                .iter()
                .fold(BigFloat::new(a.p), |sum, v| sum.add(&v.norm2(a.p), a.p, RM));
            let beta = finite(two.div(&vector_norm, a.p, RM))?;
            // Q <- Q H, the same Hermitian Householder reflector used on R.
            for row in 0..q.rows {
                let dot = vector
                    .iter()
                    .enumerate()
                    .fold(Complex::zero(a.p), |sum, (j, v)| {
                        sum.add(&q.at(row, pivot + j).mul(v, a.p), a.p)
                    })
                    .scale(&beta, a.p);
                for (j, v) in vector.iter().enumerate() {
                    let index = row * q.cols + pivot + j;
                    q.data[index] = q.data[index].sub(&dot.mul(&v.conjugate(), a.p), a.p);
                }
            }
            for c in pivot + 1..self.cols {
                let dot = vector
                    .iter()
                    .enumerate()
                    .fold(Complex::zero(a.p), |sum, (i, v)| {
                        sum.add(&v.conjugate().mul(r.at(pivot + i, c), a.p), a.p)
                    })
                    .scale(&beta, a.p);
                for (i, v) in vector.iter().enumerate() {
                    let index = (pivot + i) * self.cols + c;
                    r.data[index] = r.data[index].sub(&v.mul(&dot, a.p), a.p);
                }
            }
            // Known triangular structure of the reflector, not a tolerance Chop.
            r.data[pivot * self.cols + pivot] = alpha;
            for row in pivot + 1..self.rows {
                r.data[row * self.cols + pivot] = Complex::zero(a.p);
            }
        }
        let permuted = Self {
            rows: self.rows,
            cols: self.cols,
            data: (0..self.rows)
                .flat_map(|row| {
                    permutation
                        .iter()
                        .map(move |&column| self.at(row, column).clone())
                })
                .collect(),
        };
        let qr_error = a.relative_error(
            q.multiply(&r, a)?.difference_norm(&permuted, a)?,
            &original_norm,
        )?;
        a.guard_error("QRReconstruction", &qr_error)?;
        let orthogonality = q.orthogonality_error(a)?;
        a.guard_error("QROrthogonality", &orthogonality)?;
        let mut x = Self::zero(self.rows, self.cols, a.p);
        for row in 0..self.rows {
            x.data[row * self.cols + row] = Complex::one(a.p);
        }
        for c in self.rows..self.cols {
            for row in (0..self.rows).rev() {
                let mut value = r.at(row, c).clone();
                for j in row + 1..self.rows {
                    value = value.sub(&r.at(row, j).mul(x.at(j, c), a.p), a.p);
                }
                x.data[row * self.cols + c] = value.div(r.at(row, row), a.p);
            }
        }
        let solve_error = a.relative_error(
            r.columns(0, self.rows)
                .multiply(&x, a)?
                .difference_norm(&r, a)?,
            &original_norm,
        )?;
        a.guard_error("QRTriangularSolve", &solve_error)?;
        let mut output = Self::zero(self.rows, self.cols, a.p);
        for row in 0..self.rows {
            for (column, &original) in permutation.iter().enumerate() {
                output.data[row * self.cols + original] = x.at(row, column).clone();
            }
        }
        output.norm(a.p)?;
        let quality = BTreeMap::from([
            (
                "relative_reconstruction_error".into(),
                a.decimal(&qr_error)?,
            ),
            ("orthogonality_error".into(), a.decimal(&orthogonality)?),
            (
                "relative_triangular_solve_error".into(),
                a.decimal(&solve_error)?,
            ),
            (
                "minimum_relative_diagonal".into(),
                a.decimal(&min_relative_diagonal)?,
            ),
            ("arithmetic_bits".into(), a.p.to_string()),
        ]);
        Ok((output, permutation[..self.rows].to_vec(), quality))
    }
}
