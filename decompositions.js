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

  function lu(a, record = () => {}) {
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
        record(`Swap rows ${pivot + 1} and ${k + 1}`, u, l, [k, pivot], [k, j]);
      }
      pivots.push(j);
      for (let i = k + 1; i < m; i++) {
        const multiplier = u[i][j] / u[k][j];
        if (!multiplier) continue;
        l[i][k] = multiplier;
        for (let h = j + 1; h < n; h++) u[i][h] -= multiplier * u[k][h];
        u[i][j] = 0;
        record(`Row ${i + 1} − (${number(multiplier)}) × row ${k + 1}`, clean(u, threshold), l, [k, i], [k, j], [i, k]);
      }
    }
    return { p, l, u: clean(u, threshold), pivots };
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
    return { u: transpose(left), s, vt: right, sigma, rank };
  }

  function centerColumns(a) {
    const means = transpose(a).map(column => column.reduce((sum, value) => sum + value, 0) / a.length);
    return a.map(row => row.map((value, j) => value - means[j]));
  }

  function tableMatrix(label, symbol, a, { kind = "", edit = "", symbolic = false, highlight = [], rows = [], rowPrefix = Infinity, multiplier, cutoff } = {}) {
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
      const classes = [cellKind, rows.includes(i) && j < rowPrefix && "decomp-active-row", marked && "decomp-highlight",
        i === multiplier?.[0] && j === multiplier[1] && "decomp-multiplier",
        cutoff === 0 && i === 0 && "decomp-cut-top", cutoff === i + 1 && "decomp-cut-after"].filter(Boolean).join(" ");
      return `<span class="${classes}" ${edit ? 'data-symmetric-entry' : ""}>${show(value)}</span>`;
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
  const why = (condition, body) => `<p class="decomp-goal"><strong>What goes wrong if ${condition}?</strong></p>${body}`;
  const arrow = `<svg class="decomp-flow-arrow" viewBox="0 0 39 27" aria-hidden="true">
    <path d="M2 13.5H37m-6-5 6 5-6 5"/>
  </svg>`;

  function chart(steps) {
    return `<ol class="decomp-chart" aria-label="Worked steps" tabindex="0">
      ${steps.map(([caption, content], i) => `<li>${i ? arrow : ""}
        <div class="decomp-chart-node"><div class="decomp-chart-content">${content}</div><span>${caption}</span></div>
      </li>`).join("")}
    </ol>`;
  }

  function luChart(a, stages) {
    const split = `<svg class="decomp-lu-split" viewBox="0 0 39 180" preserveAspectRatio="none" aria-hidden="true">
      <path d="M2 90H15M15 45V135M15 45H36m-5-5 5 5-5 5M15 135H36m-5-5 5 5-5 5"/>
    </svg>`;
    return `<div class="decomp-chart-scroll" role="region" aria-label="LU worked steps" tabindex="0">
      <ol class="decomp-lu-chart">
        <li class="decomp-lu-source">${tableMatrix("", "A", a)}<span>Start with A</span></li>
        ${stages.map(({ caption, upper, lower }, i) => `<li class="decomp-lu-stage">
          ${i === 0 ? split : `<div class="decomp-lu-links">${arrow}${arrow}</div>`}
          <div class="decomp-lu-lanes">${upper}${lower}<span>${caption}</span></div>
        </li>`).join("")}
      </ol>
    </div>`;
  }

  const basisMatrix = (label, symbol, vectors) => vectors.length ?
    tableMatrix(label, symbol, transpose(vectors)) :
    `<div class="matrix-card decomp-matrix-card"><div class="matrix-label"><strong>${tex(symbol)}</strong><span>${label}</span></div>
      <p class="decomp-empty">No basis vectors</p></div>`;

  function luOutput(a, mode) {
    const stages = [{
      caption: "Start with U = A and L = I",
      upper: tableMatrix("", "U", a),
      lower: tableMatrix("", "L", eye(a.length)),
    }];
    const { p, l, u, pivots } = lu(a, (caption, upper, lower, rows, pivot, multiplier) => {
      if (mode === "factors") stages.push({
        caption,
        upper: tableMatrix("", "U", upper, { rows, highlight: [pivot] }),
        lower: tableMatrix("", "L", lower, {
          kind: "lower", rows: multiplier ? [] : rows, rowPrefix: pivot[0], multiplier,
        }),
      });
    });
    const lead = tableMatrix("", "P", p);
    const factors = [tableMatrix("", "L", l, { kind: "lower" }), tableMatrix("", "U", u, { kind: "upper" })];
    const r = pivots.length;
    const columns = pivots.map(j => j + 1).join(", ") || "none";
    if (mode === "spaces") {
      const e = triangularSolve(l, p, true);
      const steps = [["Start with A", tableMatrix("", "A", a)],
        [`Pivot columns: ${columns}`, tableMatrix("", "U", u, { highlight: pivots.map((j, i) => [i, j]) })],
        ["Rows paired with zero rows of U", tableMatrix("", "E=L^{-1}P", e)]];
      const bases = flow(
        basisMatrix("Column space", "C", pivots.map(j => vectorColumn(a, j))),
        basisMatrix("Row space", "R_0", u.slice(0, r)),
        basisMatrix("Null space", "N", nullBasis(u, pivots)),
        basisMatrix("Left null space", "N_{\\mathrm{left}}", e.slice(r)));
      return { lead, factors, steps: chart(steps) + detail("Basis vectors are shown as columns.") + bases };
    }
    stages.push({ caption: `Final factors. Rank ${r}`, upper: factors[1], lower: factors[0] });
    const key = `<div class="decomp-row-key" aria-label="Matrix highlight key">
      <span class="decomp-active-row">Rows used</span><span class="decomp-highlight">Pivot</span><span class="decomp-multiplier">Multiplier saved in L</span>
    </div>`;
    return { lead, factors, steps: key + luChart(a, stages) };
  }

  function qrOutput(a, mode, b) {
    const steps = [["Start with A", tableMatrix("", "A", a)]];
    const { q, r } = qr(a);
    const factors = [tableMatrix("", "Q", q), tableMatrix("", "R", r, { kind: "upper" })];
    const n = a[0].length;
    const rt = r.slice(0, n);
    const rhs = multiply(transpose(q), b || eye(n));
    if (rt.some((row, i) => Math.abs(row[i]) <= tolerance(a))) {
      steps.push(["A diagonal entry of R is zero", tableMatrix("", "R", r)]);
      return { factors, practice: { r, rhs }, steps: chart(steps) + detail("The columns are dependent. The bottom-up solve needs nonzero diagonal entries.") };
    }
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
    return { factors, steps: chart(steps), practice: { r, rhs, solution: x.flat() } };
  }

  function qrPlayground(kind, standardLattice) {
    const least = kind === "least";
    const plot = (side, title) => `<figure><figcaption>${title}</figcaption>
      <svg class="plot small-plot" data-qr-${side} viewBox="0 0 360 248" aria-label="${title}"></svg>
    </figure>`;
    return `<div class="decomp-qr-playground" data-qr-playground>
      <p class="decomp-work-note">Drag ${m`x`}, or focus its tip and use the arrow keys.
        ${least ? `Move ${m`Ax`} to the closest point to ${m`b`} on the shaded plane.` :
          `Try to make ${m`Ax`} land on ${m`b`}.`}</p>
      <div class="decomp-qr-plots${least ? "" : " with-map"}">
        ${plot("input", "Input space")}
        ${least ? "" : `<div class="decomp-qr-map" aria-label="Multiply by A">${m`A`}${arrow}</div>`}
        ${plot("output", least ? "Output space in Q coordinates" : "Output space")}
      </div>
      ${least ? "" : `<label class="decomp-lattice-toggle">
        <input type="checkbox" data-qr-standard-lattice ${standardLattice ? "checked" : ""}> Show standard lattice in the output space
      </label>`}
      <div class="decomp-qr-readout">
        <span>${m`x`} = <strong data-qr-coordinates></strong></span>
        <span>Residual length ${m`\lVert b-Ax\rVert`} = <strong data-qr-error></strong></span>
        <strong role="status" data-qr-status></strong>
      </div>
    </div>`;
  }

  function paintQrPlayground(host, current, kind) {
    const basisColors = [violet, "#a35b17"];
    const { x, a, b, practice } = current;
    const { unit, solution, r, rhs } = practice;
    const input = host.querySelector("[data-qr-input]");
    const output = host.querySelector("[data-qr-output]");
    const least = kind === "least";
    const incoming = graph({ width: smallWidth, height: smallHeight, unit, gridDivisions: least ? 3.5 : 5 });
    const outgoing = graph({ width: smallWidth, height: smallHeight, axes: !least, gridLines: current.standardLattice });
    const solved = solution && norm(x.map((value, i) => value - solution[i])) < 1e-10;
    const image = apply(a, x);
    const target = b.flat();
    const residual = norm(image.map((value, i) => value - target[i]));
    if (!least) identity.forEach((basis, i) => incoming.arrow(basis, basisColors[i], "e" + subscript(i + 1), null, null, 2));
    if (solved) incoming.highlightVector(x);
    incoming.arrow(x, solved ? teal : blue, "x", "qr-x", "Trial vector x");
    const focused = input.contains(document.activeElement);
    input.innerHTML = incoming.render();
    if (focused) input.querySelector("[data-handle]").focus({ preventScroll: true });

    if (least) {
      const { project } = orthographicView(42 * radians);
      const rotatedTarget = rhs.flat();
      const rotatedImage = apply(r, x);
      const extentX = .65 + Math.max(1, Math.abs(rotatedTarget[0]), Math.abs(rotatedImage[0]));
      const extentY = .65 + Math.max(1, Math.abs(rotatedTarget[1]), Math.abs(rotatedImage[1]));
      const corners = [[-extentX, -extentY, 0], [extentX, -extentY, 0], [extentX, extentY, 0], [-extentX, extentY, 0]];
      const plane = [...corners, corners[0]].map(project);
      const tip = project(rotatedImage);
      const goal = project(rotatedTarget);
      outgoing.fit(solution ? [...plane, tip, goal] : [tip, goal], 54);
      if (solution) {
        outgoing.path(plane, "#cbd3f4", { fill: "#e8ecff" });
        outgoing.path([[-extentX, 0, 0], [extentX, 0, 0]].map(project), "#bdc8ec");
        outgoing.path([[0, -extentY, 0], [0, extentY, 0]].map(project), "#bdc8ec");
        if (!solved) outgoing.point(project([rotatedTarget[0], rotatedTarget[1], 0]), violet, "closest point");
      }
      outgoing.path([tip, goal], "#a55712", { dashed: true });
      outgoing.arrow(goal, teal, "b");
      outgoing.arrow(tip, blue, solved ? "Ax̂" : "Ax", null, null, 3, 17);
    } else {
      const images = transpose(a);
      outgoing.fit([image, target, [2, 2], ...images]);
      outgoing.lattice(a, true);
      images.forEach((basis, i) => outgoing.arrow(basis, basisColors[i], "Ae" + subscript(i + 1), null, null, 2, i === 0 ? -12 : 17));
      if (!solved) {
        outgoing.path([image, target], "#a55712", { dashed: true });
        outgoing.arrow(image, blue, "Ax", null, null, 3, 17);
      }
      outgoing.arrow(target, teal, solved ? "Ax = b" : "b");
    }
    output.innerHTML = outgoing.render();

    host.querySelector("[data-qr-coordinates]").textContent = `(${x.map(fmt).join(", ")})`;
    host.querySelector("[data-qr-error]").textContent = solved && !least ? "0" : fmt(residual);
    const status = host.querySelector("[data-qr-status]");
    const message = !solution ? "The columns are dependent. Edit A to try a matrix with independent columns." :
      solved ? (least ? "Least-squares solution found" : "Solution found") : "";
    if (status.textContent !== message) status.textContent = message;
    host.querySelector("[data-qr-playground]").classList.toggle("is-solved", Boolean(solved));
  }

  function bindQrPlayground(host, getCurrent, kind) {
    let drag;
    host.addEventListener("change", event => {
      if (!event.target.matches("[data-qr-standard-lattice]")) return;
      const current = getCurrent();
      current.standardLattice = event.target.checked;
      paintQrPlayground(host, current, kind);
    });
    function move(point, snapRadius = 7) {
      const current = getCurrent();
      const { unit, solution } = current.practice;
      const limits = [(smallWidth / 2 - 25) / unit, (smallHeight / 2 - 20) / unit];
      current.x = point.map((value, i) => Math.max(-limits[i], Math.min(limits[i], value)));
      if (solution && norm(current.x.map((value, i) => value - solution[i])) * unit <= snapRadius) {
        current.x = [...solution];
      }
      paintQrPlayground(host, current, kind);
    }

    host.addEventListener("pointerdown", event => {
      if (!event.target.closest('[data-handle="qr-x"]') || event.button !== 0 || drag?.plot.isConnected) return;
      const plot = event.target.closest("[data-qr-input]");
      drag = { id: event.pointerId, plot };
      event.target.focus({ preventScroll: true });
      plot.setPointerCapture(event.pointerId);
    });
    host.addEventListener("pointermove", event => {
      if (drag?.id !== event.pointerId) return;
      const transform = drag.plot.getScreenCTM();
      if (!transform) return;
      const pointer = new DOMPoint(event.clientX, event.clientY).matrixTransform(transform.inverse());
      const { unit } = getCurrent().practice;
      move([(pointer.x - smallWidth / 2) / unit, (smallHeight / 2 - pointer.y) / unit]);
    });
    for (const type of ["pointerup", "pointercancel", "lostpointercapture"]) {
      host.addEventListener(type, event => {
        if (drag?.id === event.pointerId) drag = null;
      });
    }
    host.addEventListener("keydown", event => {
      if (!event.target.matches('[data-handle="qr-x"]')) return;
      const direction = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[event.key];
      if (!direction) return;
      event.preventDefault();
      const { x, practice: { unit } } = getCurrent();
      const step = (event.shiftKey ? 17 : 3) / unit;
      move(x.map((value, i) => value + direction[i] * step), 2.25);
    });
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

  function svdOutput(a, mode, requestedRank = 1) {
    const matrix = mode === "pca" ? centerColumns(a) : a;
    const { u, s, vt, sigma, rank } = twoColumnSvd(matrix);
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
      const k = Math.min(requestedRank, rank);
      const kept = s.map((row, i) => i < k ? row : row.map(() => 0));
      const best = multiply(multiply(u, kept), vt);
      steps.push([`Keep ${k} singular value${k === 1 ? "" : "s"}`, tableMatrix("", `\\Sigma_{${k}}`, kept, { kind: "diagonal", cutoff: k })],
        ["Closest matrix at this rank", tableMatrix("", `A_{${k}}`, best)]);
      const errors = detail(`Spectral error: <strong>${number(sigma[k] || 0)}</strong>. Frobenius error: <strong>${number(norm(sigma.slice(k)))}</strong>.`);
      return { factors, steps: chart(steps) + errors, cutoff: { k, rank } };
    } else if (mode === "spaces") {
      const left = transpose(u);
      return { factors, steps: detail(`Rank ${rank}. The columns below give orthonormal bases.`) + flow(
        basisMatrix("Column space", "R(A)", left.slice(0, rank)),
        basisMatrix("Row space", "R(A^{\\mathsf T})", vt.slice(0, rank)),
        basisMatrix("Null space", "N(A)", vt.slice(rank)),
        basisMatrix("Left null space", "N(A^{\\mathsf T})", left.slice(rank))) };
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
    const size = 46;
    const top = 12;
    const left = 12;
    const x = i => left + size * i;
    const y = i => top + size * i;
    const boxes = blocks.map(({ start, length, group }) =>
      `<rect class="jordan-tone-${group}" x="${x(start)}" y="${y(start)}" width="${length * size}" height="${length * size}" rx="4"/>`).join("");
    const cells = j.flatMap((row, i) => row.map((value, k) => `<text x="${x(k + .5)}" y="${y(i + .5)}"
      class="jordan-entry${value === 0 ? " jordan-zero" : ""}">${number(value)}</text>`)).join("");
    const labelX = 303;
    const guides = groups.map(({ value, index, blocks: members }) => {
      const lane = 20 + index * 50;
      const branches = members.map(block => ({
        y: y(block.start + block.length - .22),
        tip: x(block.start + block.length) + 3,
      }));
      const stops = [lane, ...branches.map(branch => branch.y)];
      return { value, index, lane, branches, x: 222 + index * 16,
        top: Math.min(...stops), bottom: Math.max(...stops),
        count: members.reduce((sum, member) => sum + member.length, 0) };
    });

    // Break horizontal strokes where they cross another group's vertical line.
    function horizontal(from, to, lane, own) {
      let start = from;
      let path = "";
      for (const guide of guides) {
        if (guide !== own && guide.x > from && guide.x < to && lane > guide.top && lane < guide.bottom) {
          path += `M${start} ${lane}H${guide.x - 4}`;
          start = guide.x + 4;
        }
      }
      return path + `M${start} ${lane}H${to}`;
    }

    const labels = guides.map(guide => {
      const { index, lane, x, top, bottom, branches, value, count } = guide;
      const trunk = `M${x} ${top}V${bottom}${horizontal(x, labelX - 6, lane, guide)}`;
      const links = branches.map(({ y, tip }) =>
        `<path class="jordan-branch" d="${horizontal(tip, x, y, guide)}M${tip + 7} ${y - 4}l-7 4 7 4"/>`).join("");
      return `<g class="jordan-guide jordan-tone-${index}">
        <path class="jordan-trunk" d="${trunk}"/>${links}
        <text x="${labelX}" y="${lane + 4}">λ = ${number(value)}</text>
        <text class="jordan-multiplicities" x="${labelX}" y="${lane + 19}">alg. mult. = ${count}</text>
        <text class="jordan-multiplicities" x="${labelX}" y="${lane + 33}">geo. mult. = ${branches.length}</text>
      </g>`;
    }).join("");
    return `<svg class="jordan-block-diagram" viewBox="0 0 425 226" role="img"
      aria-label="Jordan matrix with boxed blocks. ${groups.map(({ value, blocks }) =>
        `Eigenvalue ${number(value)}, block sizes ${blocks.map(block => block.length).join(", ")}, algebraic multiplicity ${blocks.reduce((sum, block) => sum + block.length, 0)}, geometric multiplicity ${blocks.length}.`).join(" ")}">
      ${boxes}
      <path class="jordan-brackets" d="M9 12H4V196H9 M199 12h5v184h-5"/>
      ${cells}${labels}
      <text class="jordan-caption" x="104" y="217">Jordan form J</text>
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

  function qrAlgorithm() {
    const coefficient = (i, j) => String.raw`\dfrac{a_{${j}}\cdot w_{${i}}}{w_{${i}}\cdot w_{${i}}}`;
    const rows = [
      [m`w_1=a_1`, m`a_1=w_1`],
      [m`w_2=a_2-${coefficient(1, 2)}w_1`,
        m`a_2=${coefficient(1, 2)}w_1+w_2`],
      [m`w_3=a_3-${coefficient(1, 3)}w_1-${coefficient(2, 3)}w_2`,
        m`a_3=${coefficient(1, 3)}w_1+${coefficient(2, 3)}w_2+w_3`],
    ];
    return `<div class="decomp-qr-method">
      ${detail(`Start with the independent columns ${m`a_1,\ldots,a_n`} of ${m`A`}. Work from left to right, subtracting the projection onto each earlier ${m`w_i`}.`)}
      <div class="decomp-qr-math-scroll" role="region" aria-label="Gram–Schmidt equations" tabindex="0">
        <table class="decomp-formula-table decomp-qr-equations">
          <thead><tr><th scope="col">Make the columns orthogonal</th><th scope="col">Rearrange to recover the original columns</th></tr></thead>
          <tbody>${rows.map(([orthogonal, original]) => `<tr><td>${orthogonal}</td><td>${original}</td></tr>`).join("")}</tbody>
        </table>
      </div>
      <div class="decomp-qr-math-scroll" role="region" aria-label="Boxed formula for the original column" tabindex="0">
        <div class="decomp-qr-expansion">${m`a_j=
          \underbrace{${coefficient(1, "j")}}_{r_{1j}}w_1+
          \underbrace{${coefficient(2, "j")}}_{r_{2j}}w_2+\cdots+
          \underbrace{\dfrac{a_j\cdot w_{j-1}}{w_{j-1}\cdot w_{j-1}}}_{r_{j-1,j}}w_{j-1}+w_j`}</div>
      </div>
      ${mathLine(m`r_{ij}=\dfrac{a_j\cdot w_i}{\lVert w_i\rVert^2}\quad(i<j),\qquad r_{jj}=1`)}
      <p class="decomp-goal"><strong>last step: normalize</strong></p>
      ${detail(`Divide each ${m`w_i`} by its length for ${m`Q`}. Multiply row ${m`i`} of the coefficient matrix by ${m`\lVert w_i\rVert`} for ${m`R`}.`)}
      <div class="decomp-qr-math-scroll" role="region" aria-label="Entrywise QR factorization" tabindex="0">
        <div class="decomp-qr-factorization">${m`
          \underbrace{\begin{bmatrix}a_1&a_2&\cdots&a_n\end{bmatrix}}_A
          =
          \underbrace{\begin{bmatrix}
            \dfrac{w_1}{\lVert w_1\rVert}&\dfrac{w_2}{\lVert w_2\rVert}&\cdots&\dfrac{w_n}{\lVert w_n\rVert}
          \end{bmatrix}}_Q
          \underbrace{\begin{bmatrix}
            \lVert w_1\rVert & r_{12}\lVert w_1\rVert & \cdots & r_{1n}\lVert w_1\rVert\\
            0 & \lVert w_2\rVert & \cdots & r_{2n}\lVert w_2\rVert\\
            \vdots & \vdots & \ddots & \vdots\\
            0 & 0 & \cdots & \lVert w_n\rVert
          \end{bmatrix}}_R`}</div>
      </div>
      ${detail(`This is the thin QR, with ${m`Q`} of size ${m`m\times n`} and ${m`R`} of size ${m`n\times n`}. For full QR, complete the columns of ${m`Q`} to an orthonormal basis and add zero rows to ${m`R`}. A zero ${m`w_j`} means the columns are dependent and this recipe cannot normalize that vector.`)}
    </div>`;
  }

  const rows = [
    {
      id: "lu", title: "LU decomposition", formula: m`PA=LU`,
      shape: `${m`P`} swaps rows. ${m`L`} has ones on the diagonal and zeros above it. ${m`U`} has zeros below the diagonal.`,
      applies: `Any real ${m`m\times n`} matrix, with row swaps.`,
      reason: why("we try elimination without swapping rows", chart([
        ["Zero in the first position", tableMatrix("", "A", [[0, 1], [1, 0]], { highlight: [[0, 0]] })],
        ["Swap the rows", tableMatrix("", "PA", [[1, 0], [0, 1]], { rows: [0, 1], highlight: [[0, 0]] })],
      ]) + detail(`Elimination would divide by the top-left zero. Swapping the rows puts a ${m`1`} there. If the remaining entries in a column are all zero, skip that column.`)),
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
      shape: `In full QR, ${m`Q`} is square with orthonormal columns. ${m`R`} has zeros below the diagonal.`,
      applies: `Any real matrix. The solve and inverse examples need independent columns.`,
      reason: why(`the columns of ${m`A`} are dependent`, chart([
        ["Three columns in two dimensions", tableMatrix("", "A", [[1, 0, 1], [0, 1, 1]])],
        ["A nonzero solution of Ax = 0", tableMatrix("", "x", col([1, 1, -1]))],
      ]) + detail(`Here the third column is the sum of the first two. QR still exists, but a matrix with more columns than rows cannot have independent columns. Without independent columns, a solution of ${m`Ax=b`} cannot be unique. An inverse also requires a square matrix.`)),
      rank: rankTable([
        [m`Q`, `Start with ${m`q_1=\dfrac{u}{\lVert u\rVert}`}. Complete to an orthonormal basis.`],
        [m`R`, m`e_1\lVert u\rVert v^{\mathsf T}`],
      ]),
      method: "Orthogonalize, then normalize",
      steps: qrAlgorithm(),
      applications: [
        ["solve", "Solve a system",
          application(`${m`A=QR`} with square, invertible ${m`A`}, and a vector ${m`b`}`, `Solve ${m`Ax=b`}.`,
            detail(`Compute ${m`c=Q^{\mathsf T}b`}. Solve ${m`Rx=c`} from the last row up. Substitute the entries of ${m`x`} you already know as you go.`)),
          example(solveMatrix, qrOutput, "solve", { b: col([5, 10]), playground: "system" })],
        ["inverse", "Find the inverse",
          application(`${m`A=QR`} with square, invertible ${m`A`}`, `Find ${m`A^{-1}`}.`,
            detail(`Solve ${m`RX=Q^{\mathsf T}`} one column at a time, starting at the bottom row. The answer is ${m`X=A^{-1}`}.`)),
          example(solveMatrix, qrOutput, "inv")],
        ["least-squares", "Least squares",
          application(`${m`A=QR`} with ${m`n`} independent columns, and a vector ${m`b`}`, `Minimize ${m`\lVert Ax-b\rVert`}.`,
            detail(`Let ${m`R_1`} be the first ${m`n`} rows of ${m`R`}. Split ${m`Q^{\mathsf T}b`} into its first ${m`n`} entries ${m`c_1`} and the rest ${m`c_2`}. Solve ${m`R_1\hat x=c_1`} from the last row up. The smallest error is ${m`\lVert c_2\rVert`}.`)),
          example(leastSquaresMatrix, qrOutput, "least", { b: col([3, 1, 5]), playground: "least" })],
      ],
    },
    {
      id: "spectral", title: "Spectral decomposition", formula: m`A=Q\Lambda Q^{\mathsf T}`,
      shape: `${m`Q`} has orthonormal eigenvectors as columns. ${m`\Lambda`} lists their eigenvalues on the diagonal.`,
      applies: "Real symmetric matrices.",
      reason: why(`${m`A`} is not symmetric`, chart([
        ["A matrix that is not symmetric", tableMatrix("", "A", [[1, 1], [0, 1]], { highlight: [[0, 1], [1, 0]] })],
        ["Only one independent eigenvector", tableMatrix("", String.raw`v\ (\lambda=1)`, col([1, 0]))],
      ]) + detail(`Symmetry guarantees an orthonormal basis of eigenvectors. It is also necessary: taking the transpose of ${m`Q\Lambda Q^{\mathsf T}`} gives the same matrix.`)),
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
      reason: why(`${m`A`} has a nonreal eigenvalue and we want a real Jordan form`, chart([
        ["A real matrix", tableMatrix("", "A", [[0, -1], [1, 0]])],
        ["Its eigenvalues", mathLine(m`\lambda=i,\,-i`)],
      ]) + detail(`The diagonal of ${m`J`} lists the eigenvalues of ${m`A`}. These two eigenvalues cannot go on a real diagonal.`)),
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
    if (!shapes[id]) return "";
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

  const exampleDisclosure = id => `<details class="maps-disclosure decomp-live-details"><summary>Live example</summary>
    <div class="decomp-example" data-example="${id}"></div></details>`;

  function detailsRow(id) {
    const [title, content, demo] = topics.get(id);
    return `<tr class="decomp-detail-row" ${expanded.has(id) ? "" : "hidden"} role="row">
      <td colspan="5" role="cell"><section class="decomp-detail" id="decomp-${id}" aria-labelledby="heading-${id}">
        <h3 id="heading-${id}">${title}</h3>
        ${content}
        ${demo ? exampleDisclosure(id) : ""}
      </section></td></tr>`;
  }

  function markup() {
    return `<section class="card decomp-reference" aria-labelledby="decomp-title">
      <div class="lab-header"><div class="heading-group"><span class="heading-icon">${icon("grid")}</span><h2 id="decomp-title">Decomposition cheat sheet</h2></div>
        <button type="button" class="icon-button decomp-close-all" data-decomp-close-all ${expanded.size ? "" : "disabled"}>Close all</button></div>
      <table class="decomp-table" role="table" aria-labelledby="decomp-title">
        <thead role="rowgroup"><tr role="row">
          ${["Decomposition", "Applies to", `Rank one (${m`A=uv^{\mathsf T}`})`, "Algorithm", "Applications"].map(label =>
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
      k: 1,
      standardLattice: true,
      x: [.45, -.55],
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
    host.innerHTML = `<div class="decomp-example-heading">
      <button type="button" class="icon-button" data-decomp-reset>${icon("reset")} Reset</button></div>
      ${demo.playground ? qrPlayground(demo.playground, current.standardLattice) : ""}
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
      ${demo.mode === "approx" ? `<label class="decomp-cut-control" data-decomp-cut-control>
        <span>Singular values to keep, ${m`k`} = <output data-decomp-cut-value></output></span>
        <input type="range" min="0" step="1" data-decomp-cut-slider>
      </label>` : ""}
      ${demo.playground ? `<details class="decomp-qr-calculation"><summary>Show QR calculation</summary>
        <div class="decomp-result" data-decomp-result aria-label="Worked example"></div></details>` :
        '<div class="decomp-result" data-decomp-result aria-label="Worked example"></div>'}`;
    renderOutput(host, demo, current);
  }

  function renderOutput(host, demo, current) {
    const output = demo.jordan ? demo.output(current.values, demo.mode, partitions[current.partition]) :
      demo.output(current.a, demo.mode, demo.mode === "approx" ? current.k : current.b);
    host.querySelector("[data-decomp-lead]").innerHTML = output.lead || "";
    const matrix = host.querySelector("[data-decomp-matrix]");
    if (matrix) matrix.innerHTML = output.matrix;
    host.querySelector("[data-decomp-factors]").innerHTML = output.factors.join("");
    host.querySelector("[data-decomp-result]").innerHTML = output.steps;
    if (output.cutoff) {
      const { k, rank } = output.cutoff;
      current.k = k;
      const slider = host.querySelector("[data-decomp-cut-slider]");
      slider.max = rank;
      slider.value = k;
      slider.disabled = rank === 0;
      host.querySelector("[data-decomp-cut-value]").value = k;
    }
    if (demo.playground) {
      const points = [[3, 3], current.x, output.practice.solution].filter(Boolean);
      current.practice = { ...output.practice, unit: fitUnit(points, smallWidth, smallHeight) };
      paintQrPlayground(host, current, demo.playground);
    }
  }

  function mountExample(host, demo = topics.get(host.dataset.example)[2]) {
    const id = host.dataset.example;
    let current = examples.get(id) || freshExample(demo);
    examples.set(id, current);
    renderExample(host, demo, current);

    if (demo.playground) bindQrPlayground(host, () => current, demo.playground);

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
      if (field.matches("[data-decomp-cut-slider]")) {
        current.k = field.valueAsNumber;
        renderOutput(host, demo, current);
        return;
      }
      const { entry, i, j } = field.dataset;
      if (!entry) return;
      const value = inputNumber(field.value);
      const valid = Number.isFinite(value) && Math.abs(value) <= 1000;
      field.setAttribute("aria-invalid", String(!valid));
      const invalid = host.querySelector('[aria-invalid="true"]');
      host.querySelector("[data-decomp-error]").textContent = invalid ? "Enter a number between −1000 and 1000." : "";
      for (const selector of ["[data-decomp-lead]", "[data-decomp-matrix]", "[data-decomp-equals]", "[data-decomp-factors]", "[data-decomp-result]", "[data-qr-playground]", "[data-decomp-cut-control]"]) {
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

  function bindExampleDisclosure(host, demo) {
    const disclosure = host.parentElement;
    disclosure.addEventListener("toggle", () => {
      if (disclosure.open && !host.hasChildNodes()) mountExample(host, demo);
    });
  }

  function bind(main) {
    const table = main.querySelector(".decomp-table");
    const closeAll = main.querySelector("[data-decomp-close-all]");
    function setExpanded(button, open) {
      const id = button.dataset.decompToggle;
      const detail = document.getElementById(button.getAttribute("aria-controls"));
      detail.closest("tr").hidden = !open;
      button.setAttribute("aria-expanded", String(open));
      if (open) expanded.add(id);
      else {
        expanded.delete(id);
        const disclosure = detail.querySelector(".decomp-live-details");
        if (disclosure) disclosure.open = false;
      }
      closeAll.disabled = !expanded.size;
    }
    for (const example of table.querySelectorAll("[data-example]")) {
      bindExampleDisclosure(example);
    }
    closeAll.addEventListener("click", () => {
      for (const button of table.querySelectorAll('[data-decomp-toggle][aria-expanded="true"]')) setExpanded(button, false);
    });
    table.addEventListener("click", event => {
      const button = event.target.closest("[data-decomp-toggle]");
      if (!button) return;
      const open = button.getAttribute("aria-expanded") === "false";
      if (open) {
        const previous = button.closest("tbody").querySelector('[data-decomp-toggle][aria-expanded="true"]');
        if (previous) setExpanded(previous, false);
      }
      setExpanded(button, open);
    });
  }

  function subspaceMethods() {
    const [, luInstructions] = topics.get("lu-spaces");
    return `<details class="maps-disclosure"><summary>LU decomposition</summary>
      ${luInstructions}${exampleDisclosure("subspaces-lu")}</details>
      <details class="maps-disclosure"><summary>Singular value decomposition (SVD)</summary>
        ${detail(`In the full SVD ${m`A=U\Sigma V^{\mathsf T}`}, let ${m`r`} be the number of positive singular values. Read the bases from the columns of ${m`U`} and ${m`V`}.`)}
        ${formulaTable([
          ["Column space", `First ${m`r`} columns of ${m`U`}`],
          ["Row space", `First ${m`r`} columns of ${m`V`}`],
          ["Null space", `Remaining columns of ${m`V`}`],
          ["Left null space", `Remaining columns of ${m`U`}`],
        ])}
        ${exampleDisclosure("subspaces-svd")}</details>`;
  }

  function bindSubspaceMethods(root, matrix) {
    bindExampleDisclosure(root.querySelector('[data-example="subspaces-lu"]'), example(matrix, luOutput, "spaces"));
    bindExampleDisclosure(root.querySelector('[data-example="subspaces-svd"]'), example(matrix, svdOutput, "spaces"));
  }

  return { section, markup, bind, subspaceMethods, bindSubspaceMethods, centerColumns, twoColumnSvd, tableMatrix, tex,
    rank: a => lu(a).pivots.length };
})();
