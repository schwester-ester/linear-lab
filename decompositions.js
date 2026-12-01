"use strict";

const decompositionLesson = (() => {
  const tex = source => `<span class="decomp-math">${katex.renderToString(source, { output: "mathml" })}</span>`;
  const m = (strings, ...values) => tex(String.raw(strings, ...values));
  const mathLine = formula => `<div class="decomp-math-line">${formula}</div>`;

  const section = {
    id: "matrix-decompositions", title: "Matrix Decompositions",
    intro: "Compare five factorizations by their matrix shapes, assumptions, and rank-one formulas. Open an algorithm or application for a worked example, then edit the entries to see what changes.",
    question: `A real ${m`6\times 6`} matrix ${m`A`} has rank 4 and characteristic polynomial ${m`t^4(t-2)^2`}. Its best rank-3 approximation has error 1 in spectral norm. If ${m`\operatorname{rank}(A^2)=3`}, what is the largest possible algebraic multiplicity of eigenvalue 1 in ${m`A^{\mathsf T}A`}?`,
    answer: n => n === 3,
    hint: `Any eigenvalue of ${m`A`} has magnitude at most ${m`\sigma_1`}. To reach the bound, try a size-3 Jordan block for zero and an upper triangular block for eigenvalue 2.`,
    why: "The eigenvalue 2 forces the largest singular value above 1, so at most three of the four positive singular values can equal 1. The construction in the answer reaches three.",
    solution: `3. The largest singular value is at least 2, so at most three positive singular values equal 1. Use blocks ${m`J_3(0)`}, ${m`[0]`}, and ${m`\begin{bmatrix}2&3\\0&2\end{bmatrix}`}. Together they give singular values ${m`4,1,1,1,0,0`}. Their ranks after squaring are ${m`1,0,2`}.`,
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

  function lu(a, record) {
    const m = a.length;
    const n = a[0].length;
    const p = eye(m), l = eye(m), u = a.map(row => [...row]);
    const pivots = [];
    const threshold = tolerance(a);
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
        record(`Swap rows ${pivot + 1} and ${k + 1}`, u, [k, j]);
      }
      pivots.push(j);
      for (let i = k + 1; i < m; i++) {
        l[i][k] = u[i][j] / u[k][j];
        for (let h = j + 1; h < n; h++) u[i][h] -= l[i][k] * u[k][h];
        u[i][j] = 0;
      }
      if (k + 1 < m) record(`Clear entries below the leading entry in column ${j + 1}`, clean(u, threshold), [k, j]);
    }
    return { p, l, u: clean(u, threshold), pivots };
  }

  function qr(a, record) {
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
      record(k, clean(r, threshold));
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
    return { u: transpose(left), s, vt: right, sigma };
  }

  function tableMatrix(label, symbol, a, { kind = "", edit = "", symbolic = false, highlight = [] } = {}) {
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
      const marked = highlight.some(([row, column]) => i === row && j === column);
      return `<span class="${cellKind}${marked ? " decomp-highlight" : ""}" ${edit ? 'data-symmetric-entry' : ""}>${show(value)}</span>`;
    })).join("");
    const accessible = edit ? `role="group" aria-label="Editable ${symbol}"` :
      `role="img" aria-label="Rows ${a.map(row => row.map(show).join(", ")).join("; ")}"`;
    return `<div class="matrix-card decomp-matrix-card">
      <div class="matrix-label"><strong>${tex(symbol)}</strong>${label ? `<span>${label}</span>` : ""}</div>
      <div class="matrix decomp-matrix${edit ? " editable" : ""}" style="--matrix-size:${a[0].length}" ${accessible}>${cells}</div>
    </div>`;
  }

  const flow = (...pieces) => `<div class="decomp-matrices">${pieces.join("")}</div>`;
  const detail = text => `<p class="decomp-detail-copy">${text}</p>`;
  const formulaTable = rows => `<table class="decomp-formula-table"><tbody>
    ${rows.map(([label, formula]) => `<tr><th scope="row">${label}</th><td>${formula}</td></tr>`).join("")}
  </tbody></table>`;
  const rankTable = (rows, intro = "") => (intro ? `<p>${intro}</p>` : "") + formulaTable(rows);
  const application = (given, goal, body) => `<p class="decomp-goal"><strong>Given ${given}. Goal: ${goal}</strong></p>${body}`;
  const arrow = `<svg class="decomp-flow-arrow" viewBox="0 0 36 27" aria-hidden="true">
    <path d="M2 20h8q5 0 6-6l.2-1.5q.8-5.5 6.3-5.5H33m-6-5 6 5-6 5"/>
  </svg>`;

  function chart(steps) {
    return `<ol class="decomp-chart" aria-label="Worked steps">
      ${steps.map(([caption, content], i) => `<li>${i ? arrow : ""}
        <div class="decomp-chart-node"><div class="decomp-chart-content">${content}</div><span>${caption}</span></div>
      </li>`).join("")}
    </ol>`;
  }

  const basisMatrix = (label, symbol, vectors) => vectors.length ?
    tableMatrix(label, symbol, transpose(vectors)) :
    `<div class="matrix-card decomp-matrix-card"><div class="matrix-label"><strong>${tex(symbol)}</strong><span>${label}</span></div>
      <p class="decomp-empty">No basis vectors</p></div>`;

  function luOutput(a, mode) {
    const steps = [["Start with A", tableMatrix("", "A", a)]];
    const { p, l, u, pivots } = lu(a, (caption, matrix, mark) => {
      if (mode === "factors") steps.push([caption, tableMatrix("", "U", matrix, { highlight: [mark] })]);
    });
    const lead = tableMatrix("", "P", p);
    const factors = [tableMatrix("", "L", l, { kind: "lower" }), tableMatrix("", "U", u, { kind: "upper" })];
    const r = pivots.length;
    const columns = pivots.map(j => j + 1).join(", ") || "none";
    if (mode === "spaces") {
      const e = triangularSolve(l, p, true);
      steps.push([`Pivot columns: ${columns}`, tableMatrix("", "U", u, { highlight: pivots.map((j, i) => [i, j]) })],
        ["Rows paired with zero rows of U", tableMatrix("", "E=L^{-1}P", e)]);
      const bases = flow(
        basisMatrix("Column space", "C", pivots.map(j => vectorColumn(a, j))),
        basisMatrix("Row space", "R_0", u.slice(0, r)),
        basisMatrix("Null space", "N", nullBasis(u, pivots)),
        basisMatrix("Left null space", "N_{\\mathrm{left}}", e.slice(r)));
      return { lead, factors, steps: chart(steps) + detail("Basis vectors are shown as columns.") + bases };
    }
    steps.push([`Finish with U. Rank: ${r}`, tableMatrix("", "U", u, { highlight: pivots.map((j, i) => [i, j]) })]);
    return { lead, factors, steps: chart(steps) };
  }

  function qrOutput(a, mode, b) {
    const steps = [["Start with A", tableMatrix("", "A", a)]];
    const { q, r } = qr(a, (k, matrix) => {
      if (mode === "factors") steps.push([`Clear below the diagonal in column ${k + 1}`, tableMatrix("", "R", matrix, { highlight: [[k, k]] })]);
    });
    const factors = [tableMatrix("", "Q", q), tableMatrix("", "R", r, { kind: "upper" })];
    const n = a[0].length;
    const rt = r.slice(0, n);
    if (mode === "factors") {
      if (steps.length === 1) steps.push(["R is already zero", tableMatrix("", "R", r, { kind: "upper" })]);
      return { factors, steps: chart(steps) };
    }
    if (rt.some((row, i) => Math.abs(row[i]) <= tolerance(a))) {
      steps.push(["A diagonal entry of R is zero", tableMatrix("", "R", r)]);
      return { factors, steps: chart(steps) + detail("The columns are dependent. The bottom-up solve needs nonzero diagonal entries.") };
    }
    const rhs = multiply(transpose(q), b || eye(n));
    const x = triangularSolve(rt, rhs.slice(0, n));
    if (mode === "inv") {
      steps.push(["Use these columns on the right", tableMatrix("", "Q^{\\mathsf T}", rhs)],
        ["Solve one column at a time", tableMatrix("", "A^{-1}", x)]);
    } else {
      steps.push(["Multiply b by the transpose of Q", tableMatrix("", "Q^{\\mathsf T}b", rhs)]);
      if (mode === "solve") steps.push(["Solve from the bottom row up", tableMatrix("", "x", x)]);
      else {
        const residual = add(b, scale(multiply(a, x), -1));
        steps.push(["Use only the first n rows", tableMatrix("", "\\hat x", x)],
          [`Error length: ${number(norm(residual.flat()))}`, tableMatrix("", "b-A\\hat x", residual)]);
      }
    }
    return { factors, steps: chart(steps) };
  }

  function spectralOutput(a, mode) {
    const { q, values } = symmetricFactors(a);
    const d = diagonal(...values);
    const qt = transpose(q);
    const factors = [tableMatrix("", "Q", q), tableMatrix("", "\\Lambda", d, { kind: "diagonal" }), tableMatrix("", "Q^{\\mathsf T}", qt)];
    const steps = [["Start with A", tableMatrix("", "A", a)]];
    if (mode === "power") {
      const cube = diagonal(...values.map(value => value ** 3));
      steps.push(["Read the eigenvalues", tableMatrix("", "\\Lambda", d, { kind: "diagonal" })],
        ["Cube each diagonal entry", tableMatrix("", "\\Lambda^3", cube, { kind: "diagonal" })],
        ["Multiply by Q and its transpose", tableMatrix("", "A^3", multiply(multiply(q, cube), qt))]);
    } else {
      steps.push(["Find the eigenvalues", tableMatrix("", "\\Lambda", d, { kind: "diagonal" })],
        ["Choose unit eigenvectors in that order", tableMatrix("", "Q", q)]);
    }
    return { factors, steps: chart(steps) };
  }

  function svdOutput(a, mode) {
    let matrix = a;
    if (mode === "pca") {
      const means = transpose(a).map(column => column.reduce((sum, value) => sum + value, 0) / a.length);
      matrix = a.map(row => row.map((value, j) => value - means[j]));
    }
    const { u, s, vt, sigma } = twoColumnSvd(matrix);
    const factors = [tableMatrix("", "U", u), tableMatrix("", "\\Sigma", s, { kind: "diagonal" }), tableMatrix("", "V^{\\mathsf T}", vt)];
    const steps = [["Start with A", tableMatrix("", "A", a)]];
    if (mode === "pca") {
      const v = transpose(vt);
      const variances = sigma.map(value => value ** 2 / (a.length - 1));
      const total = variances[0] + variances[1];
      steps.push(["Subtract each column mean", tableMatrix("", "X", matrix)],
        ["Read the principal directions", tableMatrix("", "V", v)],
        ["Find the scores", tableMatrix("", "XV", multiply(matrix, v))]);
      const variance = total ? `The first direction captures <strong>${number(100 * variances[0] / total)}%</strong> of the total variance.` :
        "The centered data have zero variance.";
      return { matrix: tableMatrix("Centered data", "X", matrix), factors, steps: chart(steps) + detail(variance) };
    }
    if (mode === "approx") {
      const kept = matrix.map((row, i) => row.map((_, j) => i === 0 && j === 0 ? sigma[0] : 0));
      const best = multiply(multiply(u, kept), vt);
      steps.push(["Keep only the largest singular value", tableMatrix("", "\\Sigma_1", kept, { kind: "diagonal" })],
        [`Error in either norm: ${number(sigma[1])}`, tableMatrix("", "A_1", best)]);
    } else {
      steps.push(["Multiply the transpose by A", tableMatrix("", "A^{\\mathsf T}A", multiply(transpose(a), a))],
        ["Find the eigenvectors", tableMatrix("", "V", transpose(vt))],
        ["Take square roots of the eigenvalues", tableMatrix("", "\\Sigma", s, { kind: "diagonal" })],
        [`Use ${m`Av_i/\sigma_i`} and complete the basis`, tableMatrix("", "U", u)]);
    }
    return { factors, steps: chart(steps) };
  }

  const partitions = [[2, 1, 1], [3, 1], [2, 2], [1, 1, 1, 1], [4]];
  const jordanDefaults = [[2, 2, -1], [2, -1], [2, 2], [2, 2, -1, -1], [2]];

  function jordanDiagram(j, blocks, groups) {
    const size = 39;
    const top = 12;
    const left = 12;
    const x = i => left + size * i;
    const y = i => top + size * i;
    const boxes = blocks.map(({ start, length, group }) =>
      `<rect class="jordan-tone-${group}" x="${x(start)}" y="${y(start)}" width="${length * size}" height="${length * size}" rx="4"/>`).join("");
    const cells = j.flatMap((row, i) => row.map((value, k) => `<text x="${x(k + .5)}" y="${y(i + .5)}"
      class="jordan-entry${value === 0 ? " jordan-zero" : ""}">${number(value)}</text>`)).join("");
    const labels = groups.map(({ value, index, blocks: members }, i) => {
      const labelY = 24 + i * 55;
      const guides = members.map(({ start, length }, k) => {
        const target = x(start + length);
        const middle = y(start + length - .18);
        const elbow = x(4) + 11 + index * 6 + k * 4;
        const bend = Math.min(6, Math.abs(middle - labelY) / 2);
        const direction = Math.sign(middle - labelY);
        const end = target + 3;
        return `<path d="M215 ${labelY} H${elbow + bend}
          Q${elbow} ${labelY} ${elbow} ${labelY + direction * bend}
          V${middle - direction * bend} Q${elbow} ${middle} ${elbow - bend} ${middle}
          H${end} m6 -4 -6 4 6 4"/>`;
      }).join("");
      const total = members.reduce((sum, block) => sum + block.length, 0);
      return `<g class="jordan-guide jordan-tone-${index}">${guides}
        <text x="220" y="${labelY + 3}">λ = ${number(value)}</text>
        <text class="jordan-multiplicities" x="220" y="${labelY + 18}">alg. mult. = ${total}</text>
        <text class="jordan-multiplicities" x="220" y="${labelY + 32}">geo. mult. = ${members.length}</text>
      </g>`;
    }).join("");
    return `<svg class="jordan-block-diagram" viewBox="0 0 332 225" role="img"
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
    const p = eye(4);
    const pinv = eye(4);
    p[3][0] = 1;
    pinv[3][0] = -1;
    const a = multiply(multiply(p, j), pinv);
    const startMatrix = tableMatrix("", "A", a);
    const jordanMatrix = tableMatrix("", "J", j, { kind: "upper" });
    const steps = [["Start with A", startMatrix]];
    if (mode === "multiplicities") {
      steps.push(["Group the blocks by eigenvalue", jordanDiagram(j, blocks, groups)]);
    } else {
      const dimensions = groups.map(({ value, blocks }) => {
        const max = Math.max(...blocks.map(block => block.length));
        const dims = Array.from({ length: max + 1 }, (_, i) =>
          blocks.reduce((sum, block) => sum + Math.min(i + 1, block.length), 0));
        return [m`\lambda=${value}`, m`(${dims.join(",")})`];
      });
      const first = groups[0].value;
      steps.push(["Read the eigenvalues", mathLine(m`\lambda\colon ${groups.map(group => group.value).join(",\\,")}`)],
        [`Subtract an eigenvalue times ${m`I`}`, tableMatrix("", "A-\\lambda_1 I", add(a, scale(eye(4), -first)))],
        [`Find the dimensions of ${m`\ker(A-\lambda I)^k`}`, formulaTable(dimensions)],
        ["Use the differences to choose block sizes", jordanMatrix],
        ["Put the basis vectors in P", tableMatrix("", "P", p)]);
    }
    return { matrix: startMatrix, factors: [tableMatrix("", "P", p), jordanMatrix, tableMatrix("", "P^{-1}", pinv)], steps: chart(steps) };
  }

  const example = (a, output, mode = "factors", extra = {}) => ({ a, output, mode, ...extra });
  const luMatrix = [[0, 0, 0], [2, 4, 2], [1, 2, 3]];
  const solveMatrix = [[3, 1], [4, 3]];
  const leastSquaresMatrix = [[1, 0], [1, 1], [1, 2]];
  const symmetricMatrix = [[3, 1], [1, 3]];
  const svdMatrix = [[3, 0], [4, 0], [0, 2]];
  const spectralExample = mode => example(symmetricMatrix, spectralOutput, mode, { kind: "symmetric" });
  const jordanExample = mode => ({ output: jordanOutput, mode, jordan: true });
  const stepList = (...steps) => `<ol>${steps.map(step => `<li>${step}</li>`).join("")}</ol>`;

  const rows = [
    {
      id: "lu", title: "LU decomposition", formula: m`PA=LU`,
      shape: `${m`P`} swaps rows. ${m`L`} has ones on the diagonal and zeros above it. ${m`U`} has zeros below the diagonal.`,
      applies: `Any real ${m`m\times n`} matrix, with row swaps.`,
      reason: chart([
        ["Zero in the first position", tableMatrix("", "A", [[0, 1], [1, 0]], { highlight: [[0, 0]] })],
        ["Swap the rows", tableMatrix("", "PA", [[1, 0], [0, 1]], { highlight: [[0, 0]] })],
      ]) + detail(`Elimination would divide by the top-left zero. Swapping the rows puts a ${m`1`} there. If the remaining entries in a column are all zero, skip that column.`),
      rank: rankTable([
        [m`P`, `Move a nonzero entry of ${m`u`} to the top.`],
        [m`L`, m`\left[\dfrac{Pu}{(Pu)_1},\,e_2,\ldots,e_m\right]`],
        [m`U`, m`e_1(Pu)_1v^{\mathsf T}`],
      ]),
      method: "Swap rows and eliminate",
      steps: stepList(
        `Start with ${m`U=A`} and ${m`P=L=I_m`}. Scan columns from left to right. Start in row ${m`k=1`}.`,
        `In column ${m`j`}, find the entry with largest absolute value in rows ${m`k`} and below. If all are zero, skip the column. Otherwise, swap its row with row ${m`k`} in ${m`U`} and ${m`P`}. In ${m`L`}, swap only their entries in the first ${m`k-1`} columns.`,
        `For each row ${m`i>k`}, set ${m`L_{ik}=U_{ij}/U_{kj}`}. Subtract ${m`L_{ik}`} times row ${m`k`} from row ${m`i`} of ${m`U`}. The chosen column is a <em>pivot column</em>. Move down one row and continue.`
      ),
      demo: example(luMatrix, luOutput),
      applications: [
        ["spaces", "Four fundamental subspaces",
          application(`${m`PA=LU`}`, "Find a basis for each of the four subspaces.", formulaTable([
            ["Column space", `Take the pivot columns from ${m`A`}.`],
            ["Row space", `Take the nonzero rows of ${m`U`}.`],
            ["Null space", `Solve ${m`Ux=0`}. Set one free variable to 1 and the rest to 0 for each basis vector.`],
            ["Left null space", `Form ${m`E=L^{-1}P`}. Transpose the rows of ${m`E`} that match zero rows of ${m`U`}.`],
          ])), example(luMatrix, luOutput, "spaces")],
        ["det", "Determinant",
          application(`${m`PA=LU`} for a square matrix`, `Find ${m`\det A`}.`,
            detail(`Multiply the diagonal entries of ${m`U`}. Change the sign if there were an odd number of row swaps.`) +
            mathLine(m`\det A=(-1)^{\#\text{ swaps}}\prod_i U_{ii}`) +
            detail(`One row swap and a diagonal of ${m`(2,3,4)`} give ${m`\det A=-24`}.`))],
      ],
    },
    {
      id: "qr", title: "QR decomposition", formula: m`A=QR`,
      shape: `${m`Q`} is square with orthonormal columns. ${m`R`} has zeros below the diagonal.`,
      applies: `Any real matrix. The solve and inverse examples need independent columns.`,
      reason: chart([
        ["Three columns in two dimensions", tableMatrix("", "A", [[1, 0, 1], [0, 1, 1]])],
        ["A nonzero solution of Ax = 0", tableMatrix("", "x", col([1, 1, -1]))],
      ]) + detail(`Here the third column is the sum of the first two. QR still exists, but a matrix with more columns than rows cannot have independent columns. Without independent columns, a solution of ${m`Ax=b`} cannot be unique. An inverse also requires a square matrix.`),
      rank: rankTable([
        [m`Q`, `Start with ${m`q_1=\dfrac{u}{\lVert u\rVert}`}. Complete to an orthonormal basis.`],
        [m`R`, m`e_1\lVert u\rVert v^{\mathsf T}`],
      ]),
      method: "Use reflections to make zeros",
      steps: stepList(
        `Start with ${m`R=A`} and ${m`Q=I_m`}. At step ${m`k`}, take ${m`x`} from column ${m`k`} of ${m`R`}, starting at row ${m`k`}. Skip the step if ${m`x=0`}.`,
        `Choose ${m`s=1`} if ${m`x_1\ge 0`}, or ${m`s=-1`} otherwise. Set ${m`w=x+s\lVert x\rVert e_1`}. Use this reflection on rows ${m`k`} and below. It leaves earlier coordinates alone.` +
          mathLine(m`H=I-\frac{2ww^{\mathsf T}}{w^{\mathsf T}w}`),
        `Multiply ${m`R`} by the reflection on the left and ${m`Q`} on the right. This zeros the entries below ${m`R_{kk}`}. Repeat through column ${m`\min(m,n)`}.`
      ),
      demo: example(leastSquaresMatrix, qrOutput),
      applications: [
        ["solve", "Solve a system",
          application(`${m`A=QR`} with square, invertible ${m`A`}, and a vector ${m`b`}`, `Solve ${m`Ax=b`}.`,
            detail(`Compute ${m`c=Q^{\mathsf T}b`}. Solve ${m`Rx=c`} from the last row up. Substitute the entries of ${m`x`} you already know as you go.`)),
          example(solveMatrix, qrOutput, "solve", { b: col([5, 10]) })],
        ["inverse", "Find the inverse",
          application(`${m`A=QR`} with square, invertible ${m`A`}`, `Find ${m`A^{-1}`}.`,
            detail(`Solve ${m`RX=Q^{\mathsf T}`} one column at a time, starting at the bottom row. The answer is ${m`X=A^{-1}`}.`)),
          example(solveMatrix, qrOutput, "inv")],
        ["least-squares", "Least squares",
          application(`${m`A=QR`} with ${m`n`} independent columns, and a vector ${m`b`}`, `Minimize ${m`\lVert Ax-b\rVert`}.`,
            detail(`Let ${m`R_1`} be the first ${m`n`} rows of ${m`R`}. Split ${m`Q^{\mathsf T}b`} into its first ${m`n`} entries ${m`c_1`} and the rest ${m`c_2`}. Solve ${m`R_1\hat x=c_1`} from the last row up. The smallest error is ${m`\lVert c_2\rVert`}.`)),
          example(leastSquaresMatrix, qrOutput, "least", { b: col([1, 2, 4]) })],
      ],
    },
    {
      id: "spectral", title: "Spectral decomposition", formula: m`A=Q\Lambda Q^{\mathsf T}`,
      shape: `${m`Q`} has orthonormal eigenvectors as columns. ${m`\Lambda`} lists their eigenvalues on the diagonal.`,
      applies: "Real symmetric matrices.",
      reason: chart([
        ["A matrix that is not symmetric", tableMatrix("", "A", [[1, 1], [0, 1]], { highlight: [[0, 1], [1, 0]] })],
        ["Only one independent eigenvector", tableMatrix("", String.raw`v\ (\lambda=1)`, col([1, 0]))],
      ]) + detail(`Symmetry guarantees an orthonormal basis of eigenvectors. It is also necessary: taking the transpose of ${m`Q\Lambda Q^{\mathsf T}`} gives the same matrix.`),
      rank: rankTable([
        [m`Q`, `Start with ${m`q_1=\dfrac{u}{\lVert u\rVert}`}. Complete to an orthonormal basis.`],
        [m`\Lambda`, m`\operatorname{diag}(v^{\mathsf T}u,0,\ldots,0)`],
      ], `Symmetry gives ${m`v=\alpha u`}.`),
      method: "Find and normalize eigenvectors",
      steps: stepList(
        `Find the roots ${m`\lambda`} of ${m`\det(tI-A)=0`}. For ${m`A=\begin{bmatrix}a&b\\b&d\end{bmatrix}`}, use` +
          mathLine(m`\lambda_{\pm}=\frac{a+d}{2}\pm\sqrt{\left(\frac{a-d}{2}\right)^2+b^2}`),
        `For each ${m`\lambda`}, find a basis of solutions to ${m`(A-\lambda I)q=0`}. Use Gram–Schmidt if that basis needs to be made orthonormal. Eigenvectors for different eigenvalues are already perpendicular.`,
        `Put those unit vectors in the columns of ${m`Q`}. Write their eigenvalues on the diagonal of ${m`\Lambda`} in the same order.`
      ),
      demo: spectralExample("factors"),
      applications: [
        ["power", "Matrix powers and functions",
          application(`${m`A=Q\Lambda Q^{\mathsf T}`}`, `Find ${m`A^k`} or ${m`e^A`}.`,
            detail(`Apply the scalar function to the diagonal entries of ${m`\Lambda`}, then multiply by ${m`Q`} and ${m`Q^{\mathsf T}`}. For example, ${m`A^3=Q\Lambda^3Q^{\mathsf T}`}.`)),
          spectralExample("power")],
        ["psd", "Quadratic forms and definiteness",
          application("A real symmetric matrix", `Tell whether ${m`x^{\mathsf T}Ax`} can be positive or negative.`,
            detail(`Set ${m`y=Q^{\mathsf T}x`}. Then ${m`x^{\mathsf T}Ax=\sum_i\lambda_i y_i^2`}. Read the sign from the eigenvalues.`) +
            formulaTable([
              ["All positive", "Positive definite"], ["All nonnegative", "Positive semidefinite"],
              ["Both signs occur", "Indefinite"], ["All negative", "Negative definite"], ["All nonpositive", "Negative semidefinite"],
            ]) + detail(`For example, eigenvalues ${m`3`} and ${m`-1`} give the form ${m`3y_1^2-y_2^2`}, which takes both signs.`))],
      ],
    },
    {
      id: "jordan", title: "Jordan canonical form", formula: m`A=PJP^{-1}`,
      shape: `${m`J`} has square blocks with ${m`\lambda`} on the diagonal and ones just above it. The columns of ${m`P`} give the new basis.`,
      applies: "Any square matrix if complex entries are allowed. A real Jordan form needs all eigenvalues to be real.",
      reason: chart([
        ["A real matrix", tableMatrix("", "A", [[0, -1], [1, 0]])],
        ["Its eigenvalues", mathLine(m`\lambda=i,\,-i`)],
      ]) + detail(`The diagonal of ${m`J`} lists the eigenvalues of ${m`A`}. These two eigenvalues cannot go on a real diagonal.`),
      rank: rankTable([
        [m`J`, `If ${m`\tau\ne 0`}, ${m`\operatorname{diag}(\tau,0,\ldots,0)`}.<br>If ${m`\tau=0`}, one block ${m`J_2(0)`} and zeros elsewhere.`],
        [m`P`, `If ${m`\tau\ne 0`}, start with ${m`u`} and add a basis of ${m`\ker(v^{\mathsf T})`}.<br>If ${m`\tau=0`}, start with ${m`u,x`}, where ${m`v^{\mathsf T}x=1`}. Complete with vectors from ${m`\ker(v^{\mathsf T})`}.`],
      ], `For square ${m`A`}, let ${m`\tau=v^{\mathsf T}u`}.`),
      method: "Find the sizes of the blocks",
      steps: stepList(
        `Find the eigenvalues. For each ${m`\lambda`}, set ${m`N=A-\lambda I`}. Find ${m`K_k=\ker N^k`} by solving ${m`N^kx=0`} for ${m`k=1,2,\ldots`} until the dimension stops growing. Set ${m`K_0=\{0\}`}.`,
        `Let ${m`d_k=\dim K_k`}. Compute ${m`b_k=d_k-d_{k-1}`}. This counts the blocks of size at least ${m`k`}. There are ${m`b_k-b_{k+1}`} blocks of size exactly ${m`k`}.`,
        `To find the columns of ${m`P`}, work from the largest size down. For each ${m`k`}, start with a basis of ${m`K_{k-1}+NK_{k+1}`} and extend it to a basis of ${m`K_k`}. For every vector ${m`w`} you add, put ${m`N^{k-1}w,\ldots,Nw,w`} into ${m`P`} in that order and add one block ${m`J_k(\lambda)`} to ${m`J`}.`
      ),
      demo: jordanExample("factors"),
      applications: [
        ["multiplicities", "Algebraic and geometric multiplicities",
          application("The Jordan blocks of a matrix", "Find both multiplicities for each eigenvalue.",
            formulaTable([
              ["Algebraic multiplicity", `Add the sizes of the blocks for ${m`\lambda`}.`],
              ["Geometric multiplicity", `Count the blocks for ${m`\lambda`}.`],
            ])), jordanExample("multiplicities")],
        ["minimal-polynomial", "Minimal polynomial",
          application("The Jordan blocks of a matrix", "Find the lowest-degree monic polynomial that gives zero when applied to the matrix.",
            detail(`For each eigenvalue, write ${m`(t-\lambda)^s`}, where ${m`s`} is the size of its largest block. Multiply these factors. A size-2 block and a size-1 block for ${m`\lambda=2`}, with a size-1 block for ${m`\lambda=-1`}, give ${m`(t-2)^2(t+1)`}.`))],
      ],
    },
    {
      id: "svd", title: "Singular value decomposition", formula: m`A=U\Sigma V^{\mathsf T}`,
      shape: `${m`U`} and ${m`V`} are square with orthonormal columns. ${m`\Sigma`} has the shape of ${m`A`}, with nonnegative entries on its diagonal.`,
      applies: `Any real ${m`m\times n`} matrix.`,
      rank: rankTable([
        [m`U`, `Start with ${m`u_1=\dfrac{u}{\lVert u\rVert}`}. Complete to an orthonormal basis.`],
        [m`V`, `Start with ${m`v_1=\dfrac{v}{\lVert v\rVert}`}. Complete to an orthonormal basis.`],
        [m`\Sigma`, `Only ${m`\sigma_1=\lVert u\rVert\lVert v\rVert`} is nonzero.`],
      ]),
      method: "Find eigenvectors of the Gram matrix",
      steps: stepList(
        `Find an orthonormal eigenbasis ${m`v_i`} of ${m`A^{\mathsf T}A`}. Put the vectors in ${m`V`}, largest eigenvalue first.`,
        `For each positive eigenvalue ${m`\lambda_i`}, set ${m`\sigma_i=\sqrt{\lambda_i}`} and ${m`u_i=Av_i/\sigma_i`}. Put the singular values on the diagonal of ${m`\Sigma`} and fill the other entries with zeros.`,
        `Use the ${m`u_i`} as the first columns of ${m`U`}. Add perpendicular unit vectors to complete an orthonormal basis of ${m`\mathbb R^m`}. The added vectors span the left null space.`
      ),
      demo: example(svdMatrix, svdOutput),
      applications: [
        ["projections", "Projections onto the four fundamental subspaces",
          application(`A full SVD and ${m`r=\operatorname{rank}A`}`, "Find the four orthogonal projection matrices.",
            detail(`Use ${m`U_r,V_r`} for the first ${m`r`} columns of ${m`U,V`} and ${m`U_0,V_0`} for the remaining columns.`) +
            formulaTable([
              ["Column space", m`U_rU_r^{\mathsf T}`], ["Row space", m`V_rV_r^{\mathsf T}`],
              ["Null space", m`V_0V_0^{\mathsf T}`], ["Left null space", m`U_0U_0^{\mathsf T}`],
            ]))],
        ["approximation", "Eckart–Young low-rank approximation",
          application(`A full SVD and a target rank ${m`k`}`, `Find a closest matrix of rank at most ${m`k`}.`,
            detail(`Keep the largest ${m`k`} singular values and set the rest to zero. Call the result ${m`\Sigma_k`}. Then ${m`A_k=U\Sigma_kV^{\mathsf T}`}.`) +
            formulaTable([
              ["Spectral-norm error", m`\lVert A-A_k\rVert_2=\sigma_{k+1}`],
              ["Frobenius-norm error", m`\lVert A-A_k\rVert_F=\sqrt{\sum_{i>k}\sigma_i^2}`],
            ])), example(svdMatrix, svdOutput, "approx")],
        ["pca", "Principal component analysis (PCA)",
          application("A data matrix with observations in rows and features in columns", "Find the directions that capture the most variance.",
            detail(`Subtract each column mean to get ${m`X`}, then take its SVD. The columns of ${m`V`} are the principal directions. The scores are ${m`XV`}. With ${m`N`} observations, the variance in direction ${m`i`} is ${m`\sigma_i^2/(N-1)`}.`)),
          example([[3, 2], [1, 2], [2, 4], [2, 0]], svdOutput, "pca")],
        ["pseudoinverse", "Pseudoinverse and minimum-norm least squares",
          application(`A full SVD of ${m`A`} and a vector ${m`b`}`, "Find the shortest vector among the least-squares solutions.",
            detail(`Transpose ${m`\Sigma`} and replace each positive ${m`\sigma_i`} with ${m`1/\sigma_i`} to get ${m`\Sigma^+`}. Leave zeros in place.`) +
            formulaTable([["Pseudoinverse", m`A^+=V\Sigma^+U^{\mathsf T}`], ["Shortest solution", m`\hat x=A^+b`]]))],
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
      ${flow(...shapes[id].map(([label, symbol, values, kind]) =>
        tableMatrix(label, symbol, values, { kind, symbolic: true })))}
    </div>`;
  }

  const topics = new Map(rows.flatMap(row => [
    [`${row.id}-algorithm`, ["Algorithm", shapePreview(row.id) + row.steps, row.demo]],
    ...(row.reason ? [[`${row.id}-why`, ["Why?", row.reason]]] : []),
    ...row.applications.map(([id, title, text, demo]) => [`${row.id}-${id}`, [title, text, demo]]),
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
          ${["Decomposition", "Applies to", `Rank one · ${m`A=uv^{\mathsf T}`}`, "Algorithm", "Applications"].map(label =>
            `<th scope="col" role="columnheader">${label}</th>`).join("")}
        </tr></thead>
        ${rows.map(row => `<tbody role="rowgroup"><tr class="decomp-summary-row" role="row">
          <th scope="row" role="rowheader"><strong>${row.title}</strong><span class="decomp-formula">${row.formula}</span><p>${row.shape}</p></th>
          <td role="cell" data-label="Applies to"><p>${row.applies}</p>${row.reason ? topicButton(`${row.id}-why`, "Why?") : ""}</td>
          <td role="cell" data-label="Rank one"><span class="decomp-mobile-math">${m`A=uv^{\mathsf T}`}</span>${row.rank}</td>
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
    const hasSeparateInput = demo.jordan || demo.mode === "pca";
    let inputs = current.b ? tableMatrix("Right-hand side", "b", current.b, { edit: "b" }) : "";
    if (demo.jordan) {
      inputs = `<label class="decomp-partition">Block sizes
        <select data-partition>${partitions.map((sizes, i) => `<option value="${i}" ${i === current.partition ? "selected" : ""}>${sizes.join(" + ")}</option>`).join("")}</select>
      </label>${current.values.map((value, i) => `<label class="decomp-jordan-input"><span>Block ${i + 1} ${m`\lambda`}</span>
        <input type="text" inputmode="text" value="${value}" data-entry="values" data-i="${i}" autocomplete="off">
      </label>`).join("")}`;
    } else if (hasSeparateInput) {
      inputs = tableMatrix("Raw data", "A", current.a, { edit: "a" });
    }
    host.innerHTML = `<div class="decomp-example-heading"><strong>Live example</strong>
      <button type="button" class="icon-button" data-decomp-reset>${icon("reset")} Reset</button></div>
      <p class="decomp-work-note">${demo.jordan ? "Change the block sizes or eigenvalues to build a new example." :
        demo.kind === "symmetric" ? "Edit the diagonal and the upper-right entry. The two off-diagonal entries stay equal." :
        "Edit the entries. Decimals and fractions work."}</p>
      <div class="decomp-equality-scroll" role="region" aria-label="Matrix and factors in one equation" tabindex="0">
        <div class="decomp-equality">
          <div data-decomp-lead></div>
          ${hasSeparateInput ? "<div data-decomp-matrix></div>" :
            tableMatrix("", "A", current.a, { kind: demo.kind, edit: "a" })}
          <strong class="decomp-equals" data-decomp-equals>=</strong>
          <div class="decomp-factor-product" data-decomp-factors></div>
        </div>
      </div>
      ${inputs ? `<div class="decomp-inputs">${inputs}</div>` : ""}
      <p class="decomp-error" role="status" data-decomp-error></p>
      <div class="decomp-result" data-decomp-result aria-label="Worked example"></div>`;
    renderOutput(host, demo, current);
  }

  function renderOutput(host, demo, current) {
    const output = demo.jordan ? demo.output(current.values, demo.mode, partitions[current.partition]) :
      demo.output(current.a, demo.mode, current.b);
    host.querySelector("[data-decomp-lead]").innerHTML = output.lead || "";
    const matrix = host.querySelector("[data-decomp-matrix]");
    if (matrix) matrix.innerHTML = output.matrix;
    host.querySelector("[data-decomp-factors]").innerHTML = output.factors.join("");
    host.querySelector("[data-decomp-result]").innerHTML = output.steps;
    for (const scroller of host.querySelectorAll(".decomp-chart")) {
      if (scroller.scrollWidth > scroller.clientWidth) scroller.tabIndex = 0;
    }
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
      for (const selector of ["[data-decomp-lead]", "[data-decomp-matrix]", "[data-decomp-equals]", "[data-decomp-factors]", "[data-decomp-result]"]) {
        const result = host.querySelector(selector);
        if (result) result.hidden = Boolean(invalid);
      }
      if (!valid) return;
      if (entry === "values") current.values[i] = value;
      else {
        current[entry][i][j] = value;
        if (demo.kind === "symmetric" && i !== j) {
          current.a[j][i] = value;
          host.querySelector("[data-symmetric-entry]").textContent = number(value);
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
