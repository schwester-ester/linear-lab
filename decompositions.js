"use strict";

const decompositionLesson = (() => {
  const section = {
    id: "matrix-decompositions", title: "Matrix Decompositions",
    intro: "Compare five factorizations by their matrix shapes, assumptions, and rank-one formulas. Open an algorithm or application for a worked example, then edit the entries to see what changes.",
    question: "A real 6 × 6 matrix has rank 4 and characteristic polynomial t⁴(t − 2)². Its best rank-3 approximation in spectral norm has error 1. Given that rank(A²) = 3, what is the largest possible algebraic multiplicity of the eigenvalue 1 of AᵀA?",
    answer: n => n === 3,
    hint: "Use |λ| ≤ ‖A‖₂ for the upper bound. For equality, use a nilpotent Jordan block of size 3 and add a shear to the 2 × 2 block with eigenvalue 2.",
    why: "At most three positive singular values can equal 1 because σ₁ ≥ 2. The blocks J₃(0), [0], and [[2, 3], [0, 2]] give singular values 4, 1, 1, 1, 0, 0 and rank(A²) = 3.",
    solution: "3. The approximation error is σ₄ = 1 and σ₁ ≥ 2, so at most three singular values equal 1. Take A = J₃(0) ⊕ [0] ⊕ [[2, 3], [0, 2]]. The last block has singular values 4 and 1, while J₃(0) contributes 1, 1, 0. Squaring leaves ranks 1, 0, and 2 in the three blocks.",
  };

  const eye = n => Array.from({ length: n }, (_, i) =>
    Array.from({ length: n }, (_, j) => Number(i === j)));
  const col = values => values.map(value => [value]);
  const dot = (a, b) => a.reduce((sum, value, i) => sum + value * b[i], 0);
  const magnitude = a => Math.max(...a.flat().map(Math.abs));
  const tolerance = a => 1e-10 * magnitude(a);
  const norm = v => Math.hypot(...v);
  const normalize = v => {
    const length = norm(v);
    return v.map(value => value / length);
  };
  const number = n => n === 0 ? "0" : String(Number(n.toPrecision(5))).replaceAll("-", "−");
  const clean = (a, threshold) => a.map(row => row.map(value => Math.abs(value) <= threshold ? 0 : value));

  function lu(a) {
    const m = a.length;
    const n = a[0].length;
    const p = eye(m), l = eye(m), u = a.map(row => [...row]);
    const pivots = [];
    const threshold = tolerance(a);
    let sign = 1;
    for (let j = 0; j < n && pivots.length < m; j++) {
      const k = pivots.length;
      let pivot = k;
      for (let i = k + 1; i < m; i++) {
        if (Math.abs(u[i][j]) > Math.abs(u[pivot][j])) pivot = i;
      }
      if (Math.abs(u[pivot][j]) <= threshold) continue;
      if (pivot !== k) {
        [p[k], p[pivot]] = [p[pivot], p[k]];
        [u[k], u[pivot]] = [u[pivot], u[k]];
        for (let i = 0; i < k; i++) [l[k][i], l[pivot][i]] = [l[pivot][i], l[k][i]];
        sign *= -1;
      }
      pivots.push(j);
      for (let i = k + 1; i < m; i++) {
        l[i][k] = u[i][j] / u[k][j];
        for (let h = j + 1; h < n; h++) u[i][h] -= l[i][k] * u[k][h];
        u[i][j] = 0;
      }
    }
    return { p, l, u: clean(u, threshold), pivots, sign };
  }

  function qr(a) {
    const m = a.length;
    const n = a[0].length;
    const r = a.map(row => [...row]);
    const qt = eye(m);
    const threshold = tolerance(a);
    for (let k = 0; k < Math.min(m, n); k++) {
      const x = r.slice(k).map(row => row[k]);
      const length = norm(x);
      if (length <= threshold) continue;
      x[0] += (x[0] < 0 ? -1 : 1) * length;
      const w = normalize(x);
      for (const [matrix, start] of [[r, k], [qt, 0]]) {
        for (let j = start; j < matrix[0].length; j++) {
          const projection = 2 * dot(w, matrix.slice(k).map(row => row[j]));
          w.forEach((value, i) => { matrix[k + i][j] -= value * projection; });
        }
      }
    }
    return { q: transpose(qt), r: clean(r, threshold) };
  }

  function triangularSolve(t, b, lower = false) {
    const x = b.map(row => [...row]);
    for (let step = 0; step < t.length; step++) {
      const i = lower ? step : t.length - 1 - step;
      const start = lower ? 0 : i + 1;
      const end = lower ? i : t.length;
      for (let j = 0; j < x[i].length; j++) {
        for (let k = start; k < end; k++) x[i][j] -= t[i][k] * x[k][j];
        x[i][j] /= t[i][i];
      }
    }
    return x;
  }

  // Null vectors from an echelon system, one per free variable.
  function nullBasis(u, pivots) {
    return u[0].flatMap((_, j) => {
      if (pivots.includes(j)) return [];
      const x = u[0].map((_, k) => Number(j === k));
      for (let i = pivots.length - 1; i >= 0; i--) x[pivots[i]] = -dot(u[i], x) / u[i][pivots[i]];
      return [x];
    });
  }

  function symmetricFactors(a) {
    const [[p, b], [, d]] = a;
    const q = rotation(Math.atan2(2 * b, p - d) / 2);
    const halfGap = Math.hypot((p - d) / 2, b);
    return { q, values: [(p + d) / 2 + halfGap, (p + d) / 2 - halfGap] };
  }

  function completeBasis(vectors, m) {
    const basis = [...vectors];
    for (const e of eye(m)) {
      const residual = [...e];
      for (const v of basis) {
        const projection = dot(v, residual);
        v.forEach((value, i) => { residual[i] -= projection * value; });
      }
      if (norm(residual) > 1e-9) basis.push(normalize(residual));
      if (basis.length === m) break;
    }
    return basis;
  }

  // A two-column teaching example. Singular values come from ‖Avᵢ‖.
  function twoColumnSvd(a) {
    const size = magnitude(a) || 1;
    const normalized = a.map(row => row.map(value => value / size));
    const { q } = symmetricFactors(multiply(transpose(normalized), normalized));
    const modes = transpose(q).map(v => {
      const av = multiply(normalized, col(v)).flat();
      return { v, av, sigma: norm(av) };
    }).sort((first, second) => second.sigma - first.sigma);
    // Remove roundoff parallel to the leading left vector before normalizing the second.
    if (modes[0].sigma > 0) {
      const u1 = normalize(modes[0].av);
      const projection = dot(u1, modes[1].av);
      modes[1].av = modes[1].av.map((value, i) => value - projection * u1[i]);
      modes[1].sigma = norm(modes[1].av);
    }
    const rank = modes.filter(({ sigma }) => sigma > 1e-10).length;
    const sigma = modes.map((mode, i) => i < rank ? mode.sigma * size : 0);
    const left = completeBasis(modes.slice(0, rank).map(({ av }) => normalize(av)), a.length);
    const right = modes.map(({ v }) => v);
    const s = a.map((row, i) => row.map((_, j) => i === j ? sigma[j] : 0));
    return { u: transpose(left), s, vt: right, sigma, rank, left, right };
  }

  function tableMatrix(label, symbol, a, { kind = "", edit = "", symbolic = false } = {}) {
    const threshold = symbolic ? 0 : 1e-12 * magnitude(a);
    const show = value => symbolic ? value : number(!edit && Math.abs(value) <= threshold ? 0 : value);
    const cells = a.flatMap((row, i) => row.map((value, j) => {
      if (edit && (kind !== "symmetric" || i <= j)) {
        return `<input type="text" inputmode="text" value="${value}" autocomplete="off"
          aria-label="${symbol}, row ${i + 1}, column ${j + 1}" data-entry="${edit}" data-i="${i}" data-j="${j}">`;
      }
      const cellKind = {
        lower: j > i ? "structural-zero" : "",
        upper: i > j ? "structural-zero" : "",
        diagonal: i !== j ? "structural-zero" : "diagonal-cell",
      }[kind] || "";
      return `<span class="${cellKind}" ${edit ? 'data-mirror' : ""}>${show(value)}</span>`;
    })).join("");
    const description = edit ? `role="group" aria-label="Editable ${label}"` :
      `role="img" aria-label="${symbol}, rows ${a.map(row => row.map(show).join(", ")).join("; ")}"`;
    return `<div class="matrix-card decomp-matrix-card">
      <div class="matrix-label"><span>${label} <small>${a.length} × ${a[0].length}</small></span><strong>${symbol}</strong></div>
      <div class="matrix decomp-matrix${edit ? " editable" : ""}" style="--matrix-size:${a[0].length}" ${description}>${cells}</div>
    </div>`;
  }

  const flow = (...pieces) => `<div class="decomp-matrices">${pieces.join("")}</div>`;
  const op = symbol => `<span class="decomp-operator">${symbol}</span>`;
  const description = text => `<p class="decomp-work-note">${text}</p>`;
  const basisMatrix = (label, symbol, vectors, dimension) => vectors.length ?
    tableMatrix(label, symbol, transpose(vectors)) :
    `<div class="matrix-card decomp-matrix-card"><div class="matrix-label"><span>${label}</span><strong>${symbol}</strong></div>
      <p class="decomp-empty">Empty basis in ℝ<sup>${dimension}</sup></p></div>`;

  function luOutput(a, mode) {
    const { p, l, u, pivots, sign } = lu(a);
    const factors = flow(tableMatrix("Row permutation", "P", p), tableMatrix("Unit lower triangular", "L", l, { kind: "lower" }),
      tableMatrix("Row echelon", "U", u, { kind: "upper" }));
    const r = pivots.length;
    const pivotInfo = description(`Rank = ${r}. Pivot columns of A: ${pivots.map(j => j + 1).join(", ") || "none"}.`);
    if (mode === "spaces") {
      const e = triangularSolve(l, p, true);
      return factors + pivotInfo + flow(
        basisMatrix("Column space", "Col A", pivots.map(j => vectorColumn(a, j)), a.length),
        basisMatrix("Row space", "Row A", u.slice(0, r), a[0].length),
        basisMatrix("Null space", "Null A", nullBasis(u, pivots), a[0].length),
        basisMatrix("Left null space", "Null Aᵀ", e.slice(r), a.length));
    }
    if (mode === "det") {
      const product = u.reduce((value, row, i) => value * row[i], sign);
      return factors + description(`det P = ${sign}. Multiply det P by the diagonal product of U to get det A = <strong>${number(product)}</strong>.`);
    }
    return factors + pivotInfo;
  }

  function qrOutput(a, mode, b) {
    const { q, r } = qr(a);
    const n = a[0].length;
    const rt = r.slice(0, n);
    const factors = flow(tableMatrix("Orthogonal", "Q", q), op("×"), tableMatrix("Upper trapezoidal", "R", r, { kind: "upper" }));
    if (mode === "factors") return factors;
    if (rt.some((row, i) => Math.abs(row[i]) <= tolerance(a))) {
      return factors + description("A lacks full column rank. The leading triangular block is singular. Use the SVD pseudoinverse for a minimum-norm solution.");
    }
    const rhs = multiply(transpose(q), b || eye(n));
    const x = triangularSolve(rt, rhs.slice(0, n));
    if (mode === "inv") {
      return factors + flow(tableMatrix("Right-hand sides", "Qᵀ", rhs), tableMatrix("Inverse from RX = Qᵀ", "A⁻¹", x));
    }
    if (mode === "solve") {
      return factors + flow(tableMatrix("Rotated right-hand side", "Qᵀb", rhs), tableMatrix("Solution from Rx = Qᵀb", "x", x));
    }
    const residual = add(b, scale(multiply(a, x), -1));
    return factors + flow(tableMatrix("Rotated right-hand side", "Qᵀb", rhs),
      tableMatrix("Least-squares solution", "x̂", x), tableMatrix("Residual", "b − Ax̂", residual)) +
      description(`Residual norm = ${number(norm(residual.flat()))}. Aᵀ(b − Ax̂) = 0 up to rounding.`);
  }

  function spectralOutput(a, mode) {
    const { q, values } = symmetricFactors(a);
    const factors = flow(tableMatrix("Orthonormal eigenvectors", "Q", q), op("×"),
      tableMatrix("Eigenvalues", "Λ", diagonal(...values), { kind: "diagonal" }), op("×"),
      tableMatrix("Transpose", "Qᵀ", transpose(q)));
    if (mode === "power") {
      const d = diagonal(...values.map(value => value ** 3));
      return factors + flow(tableMatrix("Cubed eigenvalues", "Λ³", d, { kind: "diagonal" }),
        tableMatrix("Reassembled cube", "A³", multiply(multiply(q, d), transpose(q))));
    }
    if (mode === "psd") {
      const [largest, smallest] = values;
      const threshold = tolerance(a);
      const definite = smallest > threshold ? "positive definite" :
        largest < -threshold ? "negative definite" :
        smallest < -threshold && largest > threshold ? "indefinite" :
        smallest >= -threshold && largest > threshold ? "positive semidefinite and singular" :
        smallest < -threshold ? "negative semidefinite and singular" : "the zero matrix";
      return factors + description(`A is <strong>${definite}</strong>. In eigenvector coordinates y = Qᵀx, the quadratic form is (${number(largest)})y₁² + (${number(smallest)})y₂².`);
    }
    return factors;
  }

  const projector = (vectors, n) => eye(n).map((row, i) =>
    row.map((_, j) => vectors.reduce((sum, v) => sum + v[i] * v[j], 0)));

  function svdOutput(a, mode, b) {
    if (mode === "pca") {
      const at = transpose(a);
      const means = at.map(column => column.reduce((sum, value) => sum + value, 0) / a.length);
      const centered = a.map(row => row.map((value, j) => value - means[j]));
      const { right, sigma } = twoColumnSvd(centered);
      const scores = multiply(centered, transpose(right));
      const variances = sigma.map(value => value ** 2 / (a.length - 1));
      const total = variances[0] + variances[1];
      return flow(tableMatrix("Centered observations", "X", centered),
        tableMatrix("Principal directions", "V", transpose(right)),
        tableMatrix("Principal component scores", "XV", scores),
        tableMatrix("Sample covariance", "S", scale(multiply(transpose(centered), centered), 1 / (a.length - 1)))) +
        description(`Feature means = (${means.map(number).join(", ")}). Component variances = (${variances.map(number).join(", ")}). ${total ? `PC1 explains ${number(100 * variances[0] / total)}% of the total variance.` : "The centered data have zero variance."}`);
    }
    const { u, s, vt, sigma, rank, left, right } = twoColumnSvd(a);
    const factors = flow(tableMatrix("Left orthonormal basis", "U", u), op("×"),
      tableMatrix("Singular values", "Σ", s, { kind: "diagonal" }), op("×"), tableMatrix("Right basis, transposed", "Vᵀ", vt));
    if (mode === "project") {
      return factors + flow(
        tableMatrix("Onto Col A", "UᵣUᵣᵀ", projector(left.slice(0, rank), a.length)),
        tableMatrix("Onto Null Aᵀ", "U₀U₀ᵀ", projector(left.slice(rank), a.length)),
        tableMatrix("Onto Row A", "VᵣVᵣᵀ", projector(right.slice(0, rank), 2)),
        tableMatrix("Onto Null A", "V₀V₀ᵀ", projector(right.slice(rank), 2)));
    }
    if (mode === "approx") {
      const best = a.map((row, i) => row.map((_, j) => sigma[0] * left[0][i] * right[0][j]));
      return factors + flow(tableMatrix("Best rank-at-most-one approximation", "A₁", best)) +
        description(`Spectral error ‖A − A₁‖₂ = ${number(sigma[1])}. Frobenius error ‖A − A₁‖<sub>F</sub> = ${number(sigma[1])} because only one singular value is omitted.`);
    }
    if (mode === "pinv") {
      const plus = transpose(a).map((row, i) => row.map((_, j) =>
        right.slice(0, rank).reduce((sum, v, k) => sum + v[i] * left[k][j] / sigma[k], 0)));
      return factors + flow(tableMatrix("Moore–Penrose pseudoinverse", "A⁺", plus),
        tableMatrix("Minimum-norm least-squares solution", "A⁺b", multiply(plus, b)));
    }
    return factors + description(`Numerical rank = ${rank}. The full U and V include directions for both null spaces.`);
  }

  const partitions = [[2, 1, 1], [3, 1], [2, 2], [1, 1, 1, 1], [4]];
  const jordanDefaults = [[2, 2, -1], [2, -1], [2, 2], [2, 2, -1, -1], [2]];

  function jordanDiagram(j, blocks, groups) {
    const size = 39;
    const top = 12;
    const left = 12;
    const x = i => left + size * i;
    const y = i => top + size * i;
    const edge = x(4);
    const boxes = blocks.map(({ start, length, group }) =>
      `<rect class="jordan-tone-${group}" x="${x(start)}" y="${y(start)}" width="${length * size}" height="${length * size}" rx="4"/>`).join("");
    const cells = j.flatMap((row, i) => row.map((value, k) => `<text x="${x(k + .5)}" y="${y(i + .5)}"
      class="jordan-entry${value === 0 ? " jordan-zero" : ""}">${number(value)}</text>`)).join("");
    const labels = groups.map(({ value, index, blocks: members }, i) => {
      const labelY = 26 + i * 47;
      const guides = members.map(({ start, length }, k) => {
        const target = x(start + length);
        const middle = y(start + length - .18);
        const elbow = edge + 12 + index * 6 + k * 4;
        return `<path d="M214 ${labelY} H${elbow} V${middle} H${target + 2} m5 -3 -5 3 5 3"/>`;
      }).join("");
      const total = members.reduce((sum, block) => sum + block.length, 0);
      return `<g class="jordan-guide jordan-tone-${index}">${guides}
        <text x="220" y="${labelY + 3}">λ = ${number(value)}</text>
        <text class="jordan-multiplicities" x="220" y="${labelY + 20}">alg. mult. = ${total} · geo. mult. = ${members.length}</text>
      </g>`;
    }).join("");
    return `<svg class="jordan-block-diagram" viewBox="0 0 389 203" role="img"
      aria-label="Jordan matrix with boxed blocks. ${groups.map(({ value, blocks }) =>
        `Eigenvalue ${number(value)}, block sizes ${blocks.map(block => block.length).join(", ")}, algebraic multiplicity ${blocks.reduce((sum, block) => sum + block.length, 0)}, geometric multiplicity ${blocks.length}.`).join(" ")}">
      ${boxes}
      <path class="jordan-brackets" d="M9 12H4V168H9 M171 12h5v156h-5"/>
      ${cells}${labels}
      <text class="jordan-caption" x="90" y="187">Jordan form J</text>
    </svg>`;
  }

  function jordanOutput(values, mode, lengths) {
    const j = scale(eye(4), 0);
    const groups = [];
    let start = 0;
    const blocks = lengths.map((length, k) => {
      const value = values[k];
      let group = groups.find(item => item.value === value);
      if (!group) {
        group = { value, index: groups.length, blocks: [] };
        groups.push(group);
      }
      const block = { start, length, group: group.index };
      group.blocks.push(block);
      for (let i = start; i < start + length; i++) {
        j[i][i] = value;
        if (i < start + length - 1) j[i][i + 1] = 1;
      }
      start += length;
      return block;
    });
    const diagram = jordanDiagram(j, blocks, groups);
    if (mode === "multiplicities") return diagram;
    if (mode === "minimal") {
      const polynomial = groups.map(({ value, blocks }) => {
        const largest = Math.max(...blocks.map(block => block.length));
        const factor = value === 0 ? "t" : `(t ${value < 0 ? "+" : "−"} ${number(Math.abs(value))})`;
        return factor + (largest === 1 ? "" : `<sup>${largest}</sup>`);
      }).join("");
      return diagram + description(`Minimal polynomial m<sub>A</sub>(t) = <strong>${polynomial}</strong>.`);
    }
    const p = eye(4);
    const pinv = eye(4);
    p[3][0] = 1;
    pinv[3][0] = -1;
    const a = multiply(multiply(p, j), pinv);
    const nullities = groups.map(({ value, blocks }) => {
      const max = Math.max(...blocks.map(block => block.length));
      const dims = Array.from({ length: max + 1 }, (_, i) =>
        blocks.reduce((sum, block) => sum + Math.min(i + 1, block.length), 0));
      return `λ = ${number(value)}: (${dims.join(", ")})`;
    }).join(" · ");
    return diagram + flow(tableMatrix("Original matrix", "A", a), tableMatrix("Jordan chain basis", "P", p),
      tableMatrix("Inverse basis", "P⁻¹", pinv)) +
      description(`P⁻¹AP = J. The nullities of (A − λI)<sup>k</sup> for k = 1, 2, … are ${nullities}. Each first difference counts the blocks of size ≥ k.`);
  }

  const example = (a, output, mode = "factors", extra = {}) => ({ a, output, mode, ...extra });
  const luMatrix = [[0, 0, 0], [2, 4, 2], [1, 2, 3]];
  const solveMatrix = [[3, 1], [4, 3]];
  const leastSquaresMatrix = [[1, 0], [1, 1], [1, 2]];
  const symmetricMatrix = [[3, 1], [1, 3]];
  const svdMatrix = [[3, 0], [4, 0], [0, 2]];
  const rankOne = [[1, 2], [2, 4], [0, 0]];
  const spectralExample = mode => example(symmetricMatrix, spectralOutput, mode, { kind: "symmetric" });
  const jordanExample = mode => ({ output: jordanOutput, mode, jordan: true });
  const stepList = (...steps) => `<ol>${steps.map(step => `<li>${step}</li>`).join("")}</ol>`;

  const rows = [
    {
      id: "lu", title: "LU decomposition", formula: "PA = LU",
      shape: "P, L are m × m. U is m × n. P permutes rows, L is unit lower triangular, and U is upper trapezoidal.",
      applies: "Any real m × n with pivoting.",
      reason: "Row swaps move an available nonzero pivot into place. A zero active column is skipped. With no row swaps, an invertible square A needs every leading principal minor nonzero. For example, [[0, 1], [1, 0]] needs a swap at its first pivot.",
      rank: "Choose P with (Pu)₁ ≠ 0. Take L = [(Pu)/(Pu)₁, e₂, …, eₘ] and U = e₁(Pu)₁vᵀ. Only row 1 of U is nonzero.",
      method: "Eliminate with partial pivoting",
      steps: stepList(
        "Start with U = A and P = L = Iₘ. Set the active row k = 1. Scan columns j from left to right.",
        "In column j, choose a row p ≥ k maximizing |Uₚⱼ|. If the maximum is zero, skip the column. Otherwise swap rows p and k of U and P. Swap their entries in columns 1 through k − 1 of L as well.",
        "For each i > k set Lᵢₖ = Uᵢⱼ/Uₖⱼ, then subtract Lᵢₖ times row k from row i of U. Record j as a pivot column and advance k. Stop after the last column or once all rows have pivots.",
        "Check PA = LU. The number of pivots is rank A. The leading entries of U can lie to the right of its diagonal."
      ),
      demo: example(luMatrix, luOutput),
      applications: [
        ["spaces", "Four fundamental subspaces",
          "Write U = EA with E = L⁻¹P. Take the pivot columns from the original A for Col A, and the nonzero rows of U for Row A. To get Null A, set one free variable at a time to 1 and the other free variables to 0, then back-substitute in Ux = 0. For Null Aᵀ, transpose the rows of E corresponding to zero rows of U. Each displayed basis vector is a column.",
          example(luMatrix, luOutput, "spaces")],
        ["det", "Determinant",
          "For square A, det L = 1, so det A = (−1)<sup># swaps</sup>∏ᵢ Uᵢᵢ. A zero diagonal factor gives determinant zero.",
          example(luMatrix.map((row, i) => i === 0 ? [0, 1, 0] : row), luOutput, "det")],
      ],
    },
    {
      id: "qr", title: "QR decomposition", formula: "A = QR",
      shape: "Full Q is m × m and orthogonal. R is m × n with zeros below the diagonal.",
      applies: "Any real m × n. The triangular solves below need full column rank.",
      reason: "Orthogonal reflectors still produce a full QR when an active column is zero. For m ≥ n, the leading n × n block R₁ is invertible exactly when the n columns of A are independent. If m < n, full column rank is impossible. An ordinary inverse also requires m = n.",
      rank: "Choose q₁ = u/‖u‖ and complete Q to an orthonormal basis. Then R = e₁‖u‖vᵀ. Only row 1 of R is nonzero.",
      method: "Zero entries with Householder reflections",
      steps: stepList(
        "Start R = A and Q = Iₘ. For k = 1,…,min(m,n), take x = Rₖ:ₘ,ₖ. Skip the step if x = 0.",
        "Set s = 1 if x₁ ≥ 0 and s = −1 otherwise. Set w = x + s‖x‖e₁. The reflector Hₖ acts as I − 2wwᵀ/(wᵀw) on rows k,…,m and as identity on the earlier coordinates.",
        "Update R ← HₖR and Q ← QHₖ. In the active column, Hₖ maps x to −s‖x‖e₁. Earlier zeros stay in place.",
        "Return Q and R. When m ≥ n, the thin factorization keeps the first n columns of Q and the first n rows of R. For a basic column-by-column alternative with independent columns, Gram–Schmidt subtracts earlier qᵢ(qᵢᵀaₖ), then normalizes the residual."
      ),
      demo: example(leastSquaresMatrix, qrOutput),
      applications: [
        ["solve", "Solve Ax = b",
          "For square invertible A, compute c = Qᵀb and back-substitute in Rx = c. Start with xₙ = cₙ/Rₙₙ, then use xᵢ = (cᵢ − ∑<sub>j > i</sub> Rᵢⱼxⱼ)/Rᵢᵢ.",
          example(solveMatrix, qrOutput, "solve", { b: col([5, 10]) })],
        ["inverse", "Find A⁻¹",
          "With square invertible A, take the columns of Qᵀ as right-hand sides. Back-substitute in RX = Qᵀ to solve for all columns of X = A⁻¹.",
          example(solveMatrix, qrOutput, "inv")],
        ["least-squares", "Least squares",
          "For full column rank and m ≥ n, write Qᵀb = [c₁; c₂] with c₁ of length n. In Q coordinates, the objective splits into ‖R₁x − c₁‖² + ‖c₂‖². Back-substitute in R₁x̂ = c₁. The minimum residual norm is ‖c₂‖. This example fits a line through y-values in b at the x-values in the second column of A when the first column is all ones.",
          example(leastSquaresMatrix, qrOutput, "least", { b: col([1, 2, 4]) })],
      ],
    },
    {
      id: "spectral", title: "Spectral decomposition", formula: "A = QΛQᵀ",
      shape: "Q and Λ are n × n. Q is orthogonal and Λ is real diagonal.",
      applies: "Real symmetric square matrices.",
      reason: "A = QΛQᵀ implies Aᵀ = A because Λ is real diagonal. Conversely, symmetry makes eigenspaces for distinct eigenvalues orthogonal and guarantees a full orthonormal eigenbasis. For example, [[1, 1], [0, 1]] has only one independent eigenvector.",
      rank: "Symmetry forces v = αu. Set q₁ = u/‖u‖ and extend to Q. Then Λ = diag(vᵀu, 0, …, 0) and A = (vᵀu)q₁q₁ᵀ.",
      method: "Build an orthonormal eigenbasis",
      steps: stepList(
        "Compute the real roots λ of det(tI − A) for a small exact problem. For a real symmetric 2 × 2 matrix [[a, b], [b, d]], use λ± = (a + d)/2 ± √(((a − d)/2)² + b²).",
        "For each distinct λ, solve (A − λI)z = 0. Apply Gram–Schmidt within that eigenspace and normalize the vectors. Eigenspaces for distinct eigenvalues are already mutually orthogonal.",
        "Put the resulting vectors in Q and their eigenvalues in Λ in the same order. Check QᵀQ = I and AQ = QΛ. For large numerical problems, reduce to symmetric tridiagonal form and use a symmetric eigensolver."
      ),
      demo: spectralExample("factors"),
      applications: [
        ["power", "Matrix powers and functions",
          "Since QᵀQ = I, Aᵏ = QΛᵏQᵀ. For functions such as the exponential, apply the scalar function to each diagonal entry. The live example cubes each eigenvalue and then rebuilds A³.",
          spectralExample("power")],
        ["psd", "Quadratic forms and definiteness",
          "Let y = Qᵀx. Then xᵀAx = ∑ᵢ λᵢyᵢ². All positive eigenvalues give positive definiteness, all nonnegative eigenvalues give positive semidefiniteness, and both signs give indefiniteness. Change the diagonal entries to cross these cases.",
          spectralExample("psd")],
      ],
    },
    {
      id: "jordan", title: "Jordan canonical form", formula: "A = PJP⁻¹",
      shape: "P and J are n × n. P contains Jordan chains. J is block diagonal, with λ on each block’s diagonal and 1 just above it.",
      applies: "Square matrices over ℂ. Over ℝ, the characteristic polynomial must split over ℝ for this form.",
      reason: "Similarity preserves the characteristic polynomial and Jordan form displays all its roots on the diagonal. The real matrix [[0, −1], [1, 0]] has roots ±i. Over ℂ it has a diagonal Jordan form.",
      rank: "Let τ = vᵀu, so A² = τA. If τ ≠ 0, J = diag(τ, 0, …, 0). If τ = 0, J = J₂(0) ⊕ 0ₙ₋₂. For that chain use u and any x with vᵀx = 1.",
      method: "Count blocks and build Jordan chains",
      steps: stepList(
        "Factor det(tI − A). For each eigenvalue λ put N = A − λI and Kₖ = ker Nᵏ, with K₀ = {0}. Compute dₖ = dim Kₖ by row reduction until dₖ stabilizes at the algebraic multiplicity.",
        "The number of blocks of size ≥ k is dₖ − dₖ₋₁. The number of size exactly k is (dₖ − dₖ₋₁) − (dₖ₊₁ − dₖ). Use the stabilized value for all later d’s.",
        "From largest k downward, select chain tops in Kₖ whose classes form a basis of Kₖ/(Kₖ₋₁ + NKₖ₊₁). In row-reduction terms, start with a basis for Kₖ₋₁ + NKₖ₊₁ and extend it to a basis of Kₖ. The added vectors are the tops for blocks of size k.",
        "For each chosen w, append the columns N<sup>k−1</sup>w, …, Nw, w to P in that order. Insert Jₖ(λ) in the matching position of J. Verify AP = PJ. The interactive example constructs A from chosen blocks so you can compare the nullities with the block sizes."
      ),
      demo: jordanExample("factors"),
      applications: [
        ["multiplicities", "Algebraic and geometric multiplicities",
          "For each λ, add the sizes of its blocks for the algebraic multiplicity and count those blocks for the geometric multiplicity. The first vector of each chain is an eigenvector. Blocks linked to the same label share an eigenvalue. Change a block’s λ to merge or split the groups.",
          jordanExample("multiplicities")],
        ["minimal-polynomial", "Minimal polynomial",
          "For each λ, take the size s of its largest block. Multiply (t − λ)ˢ across distinct eigenvalues. On a size-s block, (J − λI)ˢ = 0 and the preceding power is nonzero. A matrix is diagonalizable exactly when every exponent is 1.",
          jordanExample("minimal")],
      ],
    },
    {
      id: "svd", title: "Singular value decomposition", formula: "A = UΣVᵀ",
      shape: "Full U is m × m and V is n × n, both orthogonal. Σ is m × n with a nonnegative diagonal.",
      applies: "Any real m × n, including rectangular and rank-deficient matrices.",
      rank: "Set u₁ = u/‖u‖, v₁ = v/‖v‖, and σ₁ = ‖u‖‖v‖. Then A = σ₁u₁v₁ᵀ. Extend both vectors to orthonormal bases for the full SVD.",
      method: "Find right singular vectors and pair the left ones",
      steps: stepList(
        "For a small hand calculation, form the symmetric positive semidefinite Gram matrix AᵀA. Find an orthonormal eigenbasis vᵢ and sort its eigenvalues λᵢ in descending order.",
        "For each λᵢ > 0 set σᵢ = √λᵢ and uᵢ = Avᵢ/σᵢ. These uᵢ are orthonormal. The remaining vᵢ span Null A.",
        "Complete the uᵢ to an orthonormal basis of ℝᵐ by adding a basis of Null Aᵀ. Put vectors in U and V and the σᵢ on the diagonal of Σ. Set the remaining entries of Σ to zero. Keeping just positive modes gives the compact SVD.",
        "For numerical work, use an SVD routine that works directly with A, for example via bidiagonalization. Forming AᵀA squares the ratio of the largest to the smallest positive singular value and can lose accuracy."
      ),
      demo: example(svdMatrix, svdOutput),
      applications: [
        ["projections", "Projections onto the four fundamental subspaces",
          "Partition U = [Uᵣ U₀] and V = [Vᵣ V₀] after the r positive modes. The columns of Uᵣ, U₀, Vᵣ, and V₀ span Col A, Null Aᵀ, Row A, and Null A, respectively. For an orthonormal basis B, the orthogonal projector is BBᵀ. The two complementary projectors in each ambient space sum to identity.",
          example(rankOne, svdOutput, "project")],
        ["approximation", "Eckart–Young low-rank approximation",
          "Keep the k largest singular values to form Aₖ = ∑<sub>i=1</sub><sup>k</sup> σᵢuᵢvᵢᵀ. This minimizes error over matrices of rank at most k in spectral and Frobenius norms. The errors are σₖ₊₁ and √(∑<sub>i > k</sub> σᵢ²), respectively. The example keeps k = 1. The second singular value starts at 2.",
          example(svdMatrix, svdOutput, "approx")],
        ["pca", "Principal component analysis (PCA)",
          "Rows are observations and columns are features. Subtract each column mean to get X, then take its SVD. The columns of V are the principal directions, XV = UΣ gives scores, and σᵢ²/(N − 1) is the sample variance along direction i for N observations. PC1 captures the largest possible sample variance among unit directions.",
          example([[3, 2], [1, 2], [2, 4], [2, 0]], svdOutput, "pca")],
        ["pseudoinverse", "Pseudoinverse and minimum-norm least squares",
          "Transpose the shape of Σ and replace each positive σᵢ by 1/σᵢ. Keep zeros at zero. Then A⁺ = VΣ⁺Uᵀ and A⁺b is the least-squares solution of smallest Euclidean norm. Here the 3 × 2 input gives a 2 × 3 pseudoinverse.",
          example(rankOne, svdOutput, "pinv", { b: col([1, 0, 1]) })],
      ],
    },
  ];

  const general = [["⋆", "⋆", "⋆"], ["⋆", "⋆", "⋆"], ["⋆", "⋆", "⋆"]];
  const shapes = {
    lu: [
      ["One possible permutation", "P", [[0, 1, 0], [1, 0, 0], [0, 0, 1]]],
      ["Unit lower triangular", "L", [[1, 0, 0], ["ℓ₂₁", 1, 0], ["ℓ₃₁", "ℓ₃₂", 1]], "lower"],
      ["Upper trapezoidal", "U", [["u₁₁", "u₁₂"], [0, "u₂₂"], [0, 0]], "upper"],
    ],
    qr: [
      ["Orthogonal", "Q", general],
      ["Upper trapezoidal", "R", [["r₁₁", "r₁₂"], [0, "r₂₂"], [0, 0]], "upper"],
    ],
    spectral: [
      ["Orthonormal eigenvectors", "Q", general],
      ["Diagonal", "Λ", [["λ₁", 0, 0], [0, "λ₂", 0], [0, 0, "λ₃"]], "diagonal"],
      ["Transpose", "Qᵀ", general],
    ],
    jordan: [
      ["Jordan chain basis", "P", general],
      ["Blocks of sizes 2 and 1", "J", [["λ", 1, 0], [0, "λ", 0], [0, 0, "μ"]], "upper"],
      ["Inverse basis", "P⁻¹", general],
    ],
    svd: [
      ["Left singular vectors", "U", general],
      ["Rectangular diagonal", "Σ", [["σ₁", 0], [0, "σ₂"], [0, 0]], "diagonal"],
      ["Right basis, transposed", "Vᵀ", [["⋆", "⋆"], ["⋆", "⋆"]]],
    ],
  };

  function shapePreview(id) {
    return `<div class="decomp-shapes">
      ${description("Factor shapes. A star marks an entry with no prescribed zero or one.")}
      ${flow(...shapes[id].map(([label, symbol, values, kind]) =>
        tableMatrix(label, symbol, values, { kind, symbolic: true })))}
    </div>`;
  }

  const topics = new Map(rows.flatMap(row => [
    [`${row.id}-algorithm`, ["Algorithm", shapePreview(row.id) + row.steps, row.demo]],
    ...(row.reason ? [[`${row.id}-why`, ["Why these assumptions?", `<p>${row.reason}</p>`]]] : []),
    ...row.applications.map(([id, title, text, demo]) => [`${row.id}-${id}`, [title, `<p>${text}</p>`, demo]]),
  ]));
  const expanded = new Set();
  const examples = new Map();

  const topicButton = (id, title) => `<button type="button" class="decomp-toggle"
    data-decomp-toggle="${id}" aria-controls="decomp-${id}" aria-expanded="${expanded.has(id)}">${title}${icon("right")}</button>`;

  function detailsRow(id) {
    const [title, content, demo] = topics.get(id);
    return `<tr class="decomp-detail-row" ${expanded.has(id) ? "" : "hidden"} role="row">
      <td colspan="5" role="cell"><section class="decomp-detail" id="decomp-${id}" aria-labelledby="heading-${id}">
        <h3 id="heading-${id}">${title}</h3>
        ${content}
        ${demo ? `<div class="decomp-example" data-example="${id}"></div>` : ""}
      </section></td></tr>`;
  }

  function markup() {
    return `<section class="card decomp-reference" aria-labelledby="decomp-title">
      <div class="lab-header"><div class="heading-group"><span class="heading-icon">${icon("grid")}</span><h2 id="decomp-title">Decomposition cheat sheet</h2></div></div>
      <table class="decomp-table" role="table" aria-labelledby="decomp-title">
        <thead role="rowgroup"><tr role="row">
          ${["Decomposition", "Applies to", "Rank one · A = uvᵀ", "Algorithm", "Applications"].map(label =>
            `<th scope="col" role="columnheader">${label}</th>`).join("")}
        </tr></thead>
        ${rows.map(row => `<tbody role="rowgroup"><tr class="decomp-summary-row" role="row">
          <th scope="row" role="rowheader"><strong>${row.title}</strong><span class="decomp-formula">${row.formula}</span><p>${row.shape}</p></th>
          <td role="cell" data-label="Applies to"><p>${row.applies}</p>${row.reason ? topicButton(`${row.id}-why`, "Why?") : ""}</td>
          <td role="cell" data-label="Rank one · A = uvᵀ"><p>${row.rank}</p></td>
          <td role="cell" data-label="Algorithm">${topicButton(`${row.id}-algorithm`, row.method)}</td>
          <td role="cell" data-label="Applications"><div class="decomp-application-list">${row.applications.map(([id, title]) =>
            topicButton(`${row.id}-${id}`, title)).join("")}</div></td>
        </tr>
        ${row.reason ? detailsRow(`${row.id}-why`) : ""}
        ${detailsRow(`${row.id}-algorithm`)}
        ${row.applications.map(([id]) => detailsRow(`${row.id}-${id}`)).join("")}
        </tbody>`).join("")}
      </table>
    </section>`;
  }

  function freshExample(demo, partition = 0) {
    return {
      a: demo.a?.map(row => [...row]),
      b: demo.b?.map(row => [...row]),
      partition,
      values: [...jordanDefaults[partition]],
    };
  }

  function renderExample(host, demo, current) {
    let inputs;
    if (demo.jordan) {
      inputs = `<label class="decomp-partition">Block sizes
        <select data-partition>${partitions.map((sizes, i) => `<option value="${i}" ${i === current.partition ? "selected" : ""}>${sizes.join(" + ")}</option>`).join("")}</select>
      </label>${current.values.map((value, i) => `<label class="decomp-jordan-input">Block ${i + 1} λ
        <input type="text" inputmode="text" value="${value}" data-entry="values" data-i="${i}" autocomplete="off">
      </label>`).join("")}`;
    } else {
      inputs = tableMatrix(demo.mode === "pca" ? "Observations" : demo.kind === "symmetric" ? "Symmetric input" : "Input matrix",
        demo.mode === "pca" ? "Raw data" : "A", current.a, { kind: demo.kind, edit: "a" }) +
        (current.b ? tableMatrix("Right-hand side", "b", current.b, { edit: "b" }) : "");
    }
    host.innerHTML = `<div class="decomp-example-heading"><strong>Live example</strong>
      <button type="button" class="icon-button" data-decomp-reset>${icon("reset")} Reset example</button></div>
      <p class="decomp-work-note">${demo.jordan ? "Choose a block pattern and edit the eigenvalue of each block." :
        demo.kind === "symmetric" ? "Edit the diagonal and upper triangle. The lower entry mirrors the upper entry." :
        "Edit any input entry. Decimals and fractions work."}</p>
      <div class="decomp-inputs">${inputs}</div>
      <p class="decomp-error" role="status" data-decomp-error></p>
      <div class="decomp-result" data-decomp-result aria-label="Computed results"></div>`;
    renderOutput(host, demo, current);
  }

  function renderOutput(host, demo, current) {
    host.querySelector("[data-decomp-result]").innerHTML = demo.jordan ?
      demo.output(current.values, demo.mode, partitions[current.partition]) : demo.output(current.a, demo.mode, current.b);
  }

  function mountExample(host) {
    const id = host.dataset.example;
    const demo = topics.get(id)[2];
    let current = examples.get(id) || freshExample(demo);
    examples.set(id, current);
    renderExample(host, demo, current);

    const reset = (partition, focus) => {
      current = freshExample(demo, partition);
      examples.set(id, current);
      renderExample(host, demo, current);
      host.querySelector(focus).focus();
    };

    host.addEventListener("click", event => {
      if (event.target.closest("[data-decomp-reset]")) reset(0, "[data-decomp-reset]");
    });
    host.addEventListener("change", event => {
      if (event.target.matches("[data-partition]")) reset(Number(event.target.value), "[data-partition]");
    });
    host.addEventListener("input", event => {
      const field = event.target;
      const { entry, i, j } = field.dataset;
      if (!entry) return;
      const value = inputNumber(field.value);
      const valid = Number.isFinite(value) && Math.abs(value) <= 1000;
      field.setAttribute("aria-invalid", String(!valid));
      const invalid = host.querySelector('[aria-invalid="true"]');
      host.querySelector("[data-decomp-error]").textContent = invalid ? "Enter a number between −1000 and 1000." : "";
      const result = host.querySelector("[data-decomp-result]");
      result.hidden = Boolean(invalid);
      if (!valid) return;
      if (entry === "values") current.values[i] = value;
      else {
        current[entry][i][j] = value;
        if (demo.kind === "symmetric" && i !== j) {
          current.a[j][i] = value;
          host.querySelector("[data-mirror]").textContent = number(value);
        }
      }
      renderOutput(host, demo, current);
    });
  }

  function bind(main) {
    const table = main.querySelector(".decomp-table");
    for (const example of table.querySelectorAll("[data-example]")) {
      if (!example.closest("tr").hidden) mountExample(example);
    }
    table.addEventListener("click", event => {
      const button = event.target.closest("[data-decomp-toggle]");
      if (!button) return;
      const id = button.dataset.decompToggle;
      const detail = document.getElementById(button.getAttribute("aria-controls"));
      const row = detail.closest("tr");
      const open = row.hidden;
      if (open) {
        const previous = row.closest("tbody").querySelector('[data-decomp-toggle][aria-expanded="true"]');
        if (previous) {
          const previousDetail = document.getElementById(previous.getAttribute("aria-controls"));
          previousDetail.closest("tr").hidden = true;
          previous.setAttribute("aria-expanded", "false");
          expanded.delete(previous.dataset.decompToggle);
        }
      }
      row.hidden = !open;
      button.setAttribute("aria-expanded", String(open));
      if (open) {
        expanded.add(id);
        const host = detail.querySelector("[data-example]");
        if (host && !host.hasChildNodes()) mountExample(host);
      } else expanded.delete(id);
    });
  }

  return { section, markup, bind };
})();
