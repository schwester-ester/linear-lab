"use strict";

const linearMapLessons = (() => {
  const m = (strings, ...values) => `<span class="decomp-math">${katex.renderToString(String.raw(strings, ...values), { output: "mathml" })}</span>`;
  const table = (headings, rows) => `<div class="maps-table-scroll" tabindex="0" role="region" aria-label="${headings[0]} table"><table class="maps-table">
    <thead><tr>${headings.map(text => `<th scope="col">${text}</th>`).join("")}</tr></thead>
    <tbody>${rows.map(([label, ...cells]) => `<tr><th scope="row">${label}</th>${cells.map(text => `<td>${text}</td>`).join("")}</tr>`).join("")}</tbody>
    </table></div>`;
  const card = (id, title, body) => `<section class="card lab maps-card" aria-labelledby="${id}-title">
    <div class="lab-header"><div class="heading-group"><span class="heading-icon">${icon("grid")}</span><h2 id="${id}-title">${title}</h2></div></div>
    <div class="maps-body" id="${id}">${body}</div></section>`;
  const label = (text, markup) => `<label class="maps-field"><span>${text}</span>${markup}</label>`;
  const ticks = n => Array.from({ length: n }, (_, i) => i);
  const basis = n => ticks(n).map(i => ticks(n).map(j => Number(i === j)));
  const length = vector => Math.hypot(...vector);
  const times = (vector, s) => vector.map(entry => entry * s);
  const plus = (a, b) => a.map((entry, i) => entry + b[i]);
  const matrixTex = a => String.raw`\begin{bmatrix}${a.map(row => row.join("&")).join("\\\\")}\end{bmatrix}`;
  const arrow = `<svg viewBox="0 0 44 16" aria-hidden="true"><path d="M2 8h39m-7-5 7 5-7 5"/></svg>`;
  const mapArrow = (notation, reverse = false) => `<span class="maps-arrow${reverse ? " reverse" : ""}">${notation}${arrow}</span>`;
  const plot = (title, key) => `<figure class="plot-cell"><figcaption>${title}</figcaption>
    <svg class="plot small-plot" viewBox="0 0 360 248" role="group" aria-label="${title}" data-map-plot="${key}"></svg></figure>`;
  const classification = (injective, surjective) => injective && surjective ? "Bijective" : injective ? "Injective only" : surjective ? "Surjective only" : "Neither";

  const finiteCases = [
    { targets: 6, arrows: [1, 0, 3, 5, 2] },
    { targets: 4, arrows: [1, 0, 1, 3, 2] },
    { targets: 5, arrows: [2, 4, 1, 0, 3] },
    { targets: 5, arrows: [1, 0, 1, 4, 0] },
  ];
  const finiteStates = finiteCases.map(({ targets }) => ({
    choices: [false, false, false], correct: false, inverse: Array(targets).fill(-1),
  }));
  let finiteIndex = 0;
  const letter = i => "abcde"[i];
  const finiteY = (i, n) => 54 + i * 164 / (n - 1);

  function finitePanel() {
    return card("finite-maps", "Classify finite maps and build inverses", `
      <p>Injective means no two inputs share an output. Surjective means every point in the codomain is hit. Select both for a bijection.</p>
      <div class="maps-controls">
        ${label("Example", `<select data-finite-case>${finiteCases.map((_, i) => `<option value="${i}" ${i === finiteIndex ? "selected" : ""}>Map ${i + 1}</option>`).join("")}</select>`)}
      </div>
      <svg class="finite-map" viewBox="0 0 470 264" role="group" aria-label="Finite function diagram" data-finite-map></svg>
      <form class="maps-classify" data-classify><fieldset><legend>Which properties does this map have?</legend>
        ${["Injective", "Surjective", "Neither"].map((name, i) => `<label><input type="checkbox" data-property="${i}"> ${name}</label>`).join("")}
        <button type="submit" class="primary">Check classification</button>
      </fieldset></form>
      <p class="maps-status" role="status" data-classification></p>
      <div class="maps-inverse" data-inverse hidden>
        <p data-inverse-instructions></p>
        <p data-inverse-count></p>
        <div class="maps-actions"><button type="button" class="primary" data-check-inverse>Check inverse</button>
          <button type="button" class="text-button" data-clear-inverse>Clear inverse arrows</button></div>
        <p class="maps-status" role="status" data-inverse-feedback></p>
      </div>`);
  }

  function bindFinite(root) {
    const svg = root.querySelector("[data-finite-map]");
    const checks = [...root.querySelectorAll("[data-property]")];
    const classificationStatus = root.querySelector("[data-classification]");
    const inversePanel = root.querySelector("[data-inverse]");
    const inverseStatus = root.querySelector("[data-inverse-feedback]");
    let selected = null;
    let pointer;
    const current = () => finiteStates[finiteIndex];
    const example = () => finiteCases[finiteIndex];
    const properties = () => {
      const imageSize = new Set(example().arrows).size;
      return [imageSize === 5, imageSize === example().targets];
    };
    const canDraw = () => current().correct && properties().some(Boolean);
    function draw(focus) {
      const { targets, arrows } = example();
      const { inverse } = current();
      const node = (side, i, y, text) => {
        const right = side === "right";
        const x = right ? 353 : 117;
        const chosen = right && selected === i;
        const name = right ? `Output ${text}${inverse[i] >= 0 ? ` maps back to ${letter(inverse[i])}` : ""}` : `Input ${text} maps to ${arrows[i] + 1}`;
        return `<g transform="translate(${x} ${y})" data-side="${side}" data-node="${i}"
          class="finite-node${chosen ? " selected" : ""}" ${canDraw() ? 'role="button" tabindex="0"' : 'role="img"'} aria-label="${name}">
          <circle r="18" class="finite-hit"/><circle r="7"/><text x="${right ? 18 : -18}" text-anchor="${right ? "start" : "end"}" y="5">${text}</text></g>`;
      };
      svg.innerHTML = `<defs>
        <marker id="finite-forward" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0 0L8 4L0 8Z"/></marker>
        <marker id="finite-backward" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0 0L8 4L0 8Z"/></marker>
      </defs>
      <rect class="finite-box" x="43" y="33" width="93" height="211" rx="12"/>
      <rect class="finite-box" x="334" y="33" width="93" height="211" rx="12"/>
      <text class="finite-heading" x="90" y="21">Domain</text><text class="finite-heading" x="381" y="21">Codomain</text>
      <text class="finite-heading" x="235" y="43">f</text>
      ${arrows.map((j, i) => {
        const a = finiteY(i, 5), b = finiteY(j, targets);
        return `<path class="finite-forward" d="M127 ${a} C196 ${a} 274 ${b} 343 ${b}" marker-end="url(#finite-forward)"/>`;
      }).join("")}
      ${canDraw() ? inverse.map((i, j) => {
        if (i < 0) return "";
        const a = finiteY(j, targets), b = finiteY(i, 5);
        return `<path class="finite-backward" d="M343 ${a + 5} C275 ${a + 26} 197 ${b + 26} 127 ${b + 5}" marker-end="url(#finite-backward)"/>`;
      }).join("") : ""}
      <path class="finite-preview finite-backward"/>
      ${arrows.map((_, i) => node("left", i, finiteY(i, 5), letter(i))).join("")}
      ${inverse.map((_, i) => node("right", i, finiteY(i, targets), i + 1)).join("")}`;
      if (focus) svg.querySelector(`[data-side="${focus.side}"][data-node="${focus.node}"]`)?.focus();
      root.querySelector("[data-inverse-count]").textContent = `${inverse.filter(i => i >= 0).length} of ${targets} codomain points assigned.`;
    }
    function show(message) {
      const [injective, surjective] = properties();
      checks.forEach((checkbox, i) => { checkbox.checked = current().choices[i]; });
      inversePanel.hidden = !canDraw();
      const equation = injective && surjective ? m`g\circ f=\operatorname{id}` + " and " + m`f\circ g=\operatorname{id}` :
        injective ? m`g\circ f=\operatorname{id}_{\mathrm{domain}}` : m`f\circ g=\operatorname{id}_{\mathrm{codomain}}`;
      const type = injective && surjective ? "an inverse on both sides" : injective ? "a left inverse" : "a right inverse";
      root.querySelector("[data-inverse-instructions]").innerHTML = `Build <strong>${type}</strong> ${m`g`}. Drag each codomain dot to a domain dot, or select the two dots with Enter or Space. Check ${equation}.`;
      classificationStatus.textContent = message || (current().correct ?
        (canDraw() ? `Correct. ${classification(injective, surjective)}.` : "Correct. Neither property holds, so there is no left or right inverse.") : "");
      inverseStatus.textContent = "";
      draw();
    }
    function assign(i, focus) {
      if (selected === null) return;
      current().inverse[selected] = i;
      selected = null;
      inverseStatus.textContent = "";
      draw(focus);
    }
    root.querySelector("[data-finite-case]").addEventListener("change", event => {
      finiteIndex = Number(event.target.value);
      selected = null;
      show();
    });
    root.querySelector("[data-classify]").addEventListener("submit", event => {
      event.preventDefault();
      const [injective, surjective] = properties();
      const correct = current().choices.every((value, i) => value === [injective, surjective, !injective && !surjective][i]);
      current().correct = correct;
      selected = null;
      show(correct ? "" : "Try again. Look for shared outputs and for codomain points without an incoming arrow.");
    });
    checks.forEach((checkbox, i) => checkbox.addEventListener("change", () => {
      const next = current().choices;
      next[i] = checkbox.checked;
      if (checkbox.checked) {
        if (i === 2) next[0] = next[1] = false;
        else next[2] = false;
      }
      current().correct = false;
      selected = null;
      show();
    }));
    root.querySelector("[data-check-inverse]").addEventListener("click", () => {
      const { inverse } = current();
      const { arrows } = example();
      const [left, right] = properties();
      if (inverse.includes(-1)) inverseStatus.textContent = "Assign one arrow to every codomain point.";
      else if (left && arrows.some((j, i) => inverse[j] !== i)) inverseStatus.textContent = "For a left inverse, follow f then g. Each domain point must return to itself.";
      else if (right && inverse.some((i, j) => arrows[i] !== j)) inverseStatus.textContent = "For a right inverse, follow g then f. Each codomain point must return to itself.";
      else inverseStatus.textContent = "Correct. Your inverse returns every point to itself in the required composition.";
    });
    root.querySelector("[data-clear-inverse]").addEventListener("click", () => {
      current().inverse.fill(-1);
      selected = null;
      show();
    });
    svg.addEventListener("keydown", event => {
      const item = event.target.closest("[data-node]");
      if (!canDraw() || !item || !["Enter", " "].includes(event.key)) return;
      event.preventDefault();
      const { side, node: i } = item.dataset;
      if (side === "right") {
        selected = Number(i);
        draw({ side, node: i });
      } else assign(Number(i), { side, node: i });
    });
    svg.addEventListener("pointerdown", event => {
      const item = event.target.closest("[data-node]");
      if (!canDraw() || !item || event.button !== 0) return;
      if (item.dataset.side === "left") {
        assign(Number(item.dataset.node));
        return;
      }
      selected = Number(item.dataset.node);
      pointer = event.pointerId;
      svg.setPointerCapture(pointer);
      draw();
    });
    function point(event) {
      return new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse());
    }
    svg.addEventListener("pointermove", event => {
      if (event.pointerId !== pointer || selected === null) return;
      const { x, y } = point(event);
      svg.querySelector(".finite-preview").setAttribute("d", `M343 ${finiteY(selected, example().targets)}L${x} ${y}`);
    });
    svg.addEventListener("pointerup", event => {
      if (event.pointerId !== pointer) return;
      pointer = undefined;
      const { x, y } = point(event);
      const hit = ticks(5).find(i => Math.hypot(x - 117, y - finiteY(i, 5)) < 23);
      if (hit !== undefined) assign(hit);
      else draw();
    });
    svg.addEventListener("pointercancel", () => {
      pointer = undefined;
      selected = null;
      draw();
    });
    show();
  }

  const mapCases = [
    ["Injective only (2 → 3)", [[1, 0], [0, 1], [.6, .7]]],
    ["Surjective only (3 → 2)", [[1, .2, .6], [.2, 1, .7]]],
    ["Bijective (2 → 2)", [[1.4, .4], [-.4, 1.1]]],
    ["Neither (2 → 2)", [[1, 2], [.5, 1]]],
  ];
  let linearIndex = 0;
  const linearMatrices = mapCases.map(([, a]) => a.map(row => [...row]));
  const viewAngle = 34 * Math.PI / 180;

  function drawLattice(g, directions, span, project) {
    const zero = directions[0].map(() => 0);
    const position = coefficients => coefficients.reduce((point, coefficient, i) =>
      plus(point, times(directions[i], coefficient)), zero);
    directions.forEach((_, direction) => {
      let offsets = [[]];
      directions.forEach((__, axis) => {
        const values = axis === direction ? [0] : ticks(2 * span + 1).map(i => i - span);
        offsets = offsets.flatMap(prefix => values.map(i => [...prefix, i]));
      });
      for (const offset of offsets) {
        const ends = [-span, span].map(value => {
          const point = [...offset];
          point[direction] = value;
          return project(position(point));
        });
        if (length(plus(ends[0], times(ends[1], -1))) > 1e-10) g.path(ends, "#d2dcf3");
      }
    });
  }

  function linearPanel() {
    return card("linear-map-lab", "See injectivity and surjectivity in a lattice", `
      <div class="maps-controls">${label("Starting example", `<select data-linear-case>
        ${mapCases.map(([name], i) => `<option value="${i}" ${i === linearIndex ? "selected" : ""}>${name}`).join("")}</select>`)}
        <button type="button" class="text-button" data-linear-reset>Reset matrix</button></div>
      <p>Drag an image of a basis vector or edit its column. In the 3D view, dragging changes the first two coordinates. Edit the third coordinate in the matrix.</p>
      <div class="maps-pair">
        ${plot("Domain lattice", "linear-in")}<div class="maps-arrows">${mapArrow(m`A`)}</div>${plot("Mapped lattice in the codomain", "linear-out")}
      </div>
      <div class="maps-matrix-result"><div data-linear-matrix></div><p class="maps-status" role="status" data-linear-result></p></div>`);
  }

  function bindLinear(root) {
    const incoming = root.querySelector('[data-map-plot="linear-in"]');
    const outgoing = root.querySelector('[data-map-plot="linear-out"]');
    const editor = root.querySelector("[data-linear-matrix]");
    const result = root.querySelector("[data-linear-result]");
    const a = () => linearMatrices[linearIndex];
    const camera = orthographicView(viewAngle);
    const flat = vector => vector;
    let drag;
    let outputUnit;
    function renderEditor() {
      const values = a();
      editor.innerHTML = `<fieldset class="maps-matrix"><legend>Matrix ${m`A`}</legend>
        <div class="matrix editable" style="--matrix-size:${values[0].length}">${values.map((row, i) =>
          row.map((value, j) => `<input type="text" inputmode="text" value="${value}" data-r="${i}" data-c="${j}"
            aria-label="A row ${i + 1}, column ${j + 1}">`).join("")).join("")}</div></fieldset>`;
    }
    function draw(focusColumn) {
      const vectors = transpose(a());
      const n = vectors.length, rows = a().length;
      const inputProject = n === 3 ? camera.project : flat;
      const outputProject = rows === 3 ? camera.project : flat;
      const colors = [blue, violet, teal];
      const left = graph({ width: smallWidth, height: smallHeight, axes: n === 2, unit: 37 });
      const right = graph({ width: smallWidth, height: smallHeight, axes: rows === 2, unit: drag?.unit });
      if (n === 3) drawLattice(left, basis(n), 2, inputProject);
      basis(n).forEach((vector, i) => left.arrow(inputProject(vector), colors[i], "e" + subscript(i + 1)));
      right.fit([...vectors.map(outputProject), [2.5, 2.5]], 36);
      outputUnit = right.unit;
      const rank = decompositionLesson.rank(a());
      if (rank === 1) {
        const longest = [...vectors].sort((first, second) => length(second) - length(first))[0];
        right.through(outputProject(longest), "#6575c2");
      } else if (rank > 1) drawLattice(right, vectors, 2, outputProject);
      vectors.forEach((vector, i) => right.arrow(outputProject(vector), colors[i], "Ae" + subscript(i + 1),
        String(i), `Image of basis vector ${i + 1}`, 3, i % 2 === 0 ? -11 : 18));
      incoming.innerHTML = left.render();
      outgoing.innerHTML = right.render();
      if (focusColumn !== undefined) outgoing.querySelector(`[data-handle="${focusColumn}"]`)?.focus({ preventScroll: true });
      const kind = classification(rank === n, rank === rows);
      result.textContent = `${kind}. Rank ${rank}. Kernel dimension ${n - rank}. Codomain dimension ${rows}.`;
    }
    function edited() {
      if (editor.querySelector('[aria-invalid="true"]')) result.textContent = "Enter a number from −20 to 20 in each highlighted cell.";
      else draw();
    }
    function setColumn(j, vector, focus) {
      a().forEach((row, i) => {
        const input = editor.querySelector(`[data-r="${i}"][data-c="${j}"]`);
        row[j] = Math.round(Math.max(-20, Math.min(20, vector[i])) * 20) / 20;
        input.value = row[j];
        input.removeAttribute("aria-invalid");
      });
      draw(focus ? j : undefined);
      if (editor.querySelector('[aria-invalid="true"]')) edited();
    }
    function select() {
      renderEditor();
      draw();
    }
    root.querySelector("[data-linear-case]").addEventListener("change", event => {
      linearIndex = Number(event.target.value);
      select();
    });
    root.querySelector("[data-linear-reset]").addEventListener("click", () => {
      linearMatrices[linearIndex] = mapCases[linearIndex][1].map(row => [...row]);
      select();
    });
    editor.addEventListener("input", event => {
      const field = event.target;
      const value = inputNumber(field.value);
      const valid = Number.isFinite(value) && Math.abs(value) <= 20;
      field.setAttribute("aria-invalid", String(!valid));
      if (valid) a()[field.dataset.r][field.dataset.c] = value;
      edited();
    });
    outgoing.addEventListener("pointerdown", event => {
      const handle = event.target.closest("[data-handle]");
      if (!handle || drag || event.button !== 0) return;
      drag = { id: event.pointerId, column: Number(handle.dataset.handle), unit: outputUnit };
      outgoing.setPointerCapture(event.pointerId);
    });
    outgoing.addEventListener("pointermove", event => {
      if (event.pointerId !== drag?.id) return;
      const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(outgoing.getScreenCTM().inverse());
      const x = (point.x - smallWidth / 2) / drag.unit;
      const y = (smallHeight / 2 - point.y) / drag.unit;
      const z = a()[2]?.[drag.column];
      const along = z === undefined ? 0 : (z * Math.cos(Math.PI / 6) - y) / Math.sin(Math.PI / 6);
      const vector = z === undefined ? [x, y] :
        [Math.cos(viewAngle) * along - Math.sin(viewAngle) * x, Math.sin(viewAngle) * along + Math.cos(viewAngle) * x, z];
      setColumn(drag.column, vector, false);
    });
    for (const type of ["pointerup", "pointercancel", "lostpointercapture"]) {
      outgoing.addEventListener(type, event => {
        if (event.pointerId !== drag?.id) return;
        drag = undefined;
        edited();
      });
    }
    outgoing.addEventListener("keydown", event => {
      const handle = event.target.dataset.handle;
      const delta = { ArrowLeft: [-.1, 0], ArrowRight: [.1, 0], ArrowDown: [0, -.1], ArrowUp: [0, .1] }[event.key];
      if (handle === undefined || !delta) return;
      event.preventDefault();
      setColumn(Number(handle), a().map((row, i) => row[handle] + (delta[i] || 0)), true);
    });
    select();
  }

  const dimensions = { n: 2, m: 5, r: 2, example: "coordinates" };
  const dimensionCases = {
    coordinates: { title: "V → ℝ⁵", size: 5, goal: "Can an injective map exist?", answer: "Yes. Send the two basis vectors to two different standard basis vectors in ℝ⁵." },
    matrices: { title: "V → ℝ²ˣ²", size: 4, goal: "Can a surjective map exist?", answer: "No. A 2 × 2 matrix has four independent entries, and two domain directions can span at most two of them." },
    polynomials: { title: "V → P₁(ℝ)", size: 2, goal: "Can a bijective map exist?", answer: "Yes. Send x to 1 and x² to x, so the two basis vectors map to a basis." },
  };
  const dimensionRange = (key, title) => label(`${title} <output data-dimension-value="${key}"></output>`,
    `<input type="range" min="0" max="6" step="1" data-dimension="${key}">`);

  function dimensionPanel() {
    return card("map-dimensions", "A map can exist without every map having that property", `
      <div class="maps-controls">${label("Choose a homework example", `<select data-dimension-example>
        ${Object.entries(dimensionCases).map(([key, item]) => `<option value="${key}">${item.title}`).join("")}
        <option value="custom">Choose your own dimensions</option></select>`)}</div>
      <div class="maps-context" data-dimension-context></div>
      <div class="maps-sliders">
        ${dimensionRange("n", "Domain dimension")}
        ${dimensionRange("m", "Codomain dimension")}
        ${dimensionRange("r", "Rank of the map you build")}
      </div>
      <div class="maps-dimension-visual">
        <div><div class="maps-capacity" data-capacity></div>
          <p class="maps-key"><span class="maps-dot"></span> Reached codomain direction <span class="maps-dot unused"></span> Unreached codomain direction</p></div>
        <div data-dimension-comparison></div>
      </div>
      <p class="maps-dimension-example" data-dimension-formula></p>`);
  }

  function bindDimensions(root) {
    const select = root.querySelector("[data-dimension-example]");
    const sliders = [...root.querySelectorAll("[data-dimension]")];
    function draw() {
      const { n, m: rows, r, example } = dimensions;
      const scenario = dimensionCases[example];
      select.value = example;
      sliders.forEach(input => {
        if (input.dataset.dimension === "r") input.max = Math.min(n, rows);
        input.value = dimensions[input.dataset.dimension];
        root.querySelector(`[data-dimension-value="${input.dataset.dimension}"]`).value = input.value;
      });
      root.querySelector("[data-dimension-context]").innerHTML = scenario ? `
        <p>${m`V=\{ax+bx^2:a,b\in\mathbb R\}`} is a subspace of ${m`P_3(\mathbb R)`} because it is the span of ${m`x,x^2`}. These two vectors are independent because ${m`ax+bx^2=0`} forces ${m`a=b=0`}.</p>
        <p><strong>${scenario.goal}</strong> ${scenario.answer}</p>` :
        "<p>Choose the dimensions first. Then change the rank to build different maps between the same spaces.</p>";
      const sites = count => ticks(count).map(i => 35 + i * 38);
      const ys = sites(Math.max(n, rows));
      const zeroY = 45 + Math.max(n, rows) * 38;
      const bottom = zeroY + 25;
      const dots = (count, x, prefix) => ticks(count).map(i =>
        `<circle class="capacity-dot${i < r ? " reached" : ""}" cx="${x}" cy="${ys[i]}" r="6"/>
        <text x="${x + (x < 200 ? -15 : 15)}" y="${ys[i] + 4}" text-anchor="${x < 200 ? "end" : "start"}">${prefix}${i + 1}</text>`).join("");
      root.querySelector("[data-capacity]").innerHTML = `<svg viewBox="0 0 400 ${bottom}" role="img"
        aria-label="A rank ${r} map sends ${r} domain basis vectors to distinct codomain basis vectors and the other ${n - r} to zero.">
        <text x="92" y="15" text-anchor="middle">Domain basis</text><text x="308" y="15" text-anchor="middle">Codomain basis</text>
        ${ticks(n).map(i => `<path class="capacity-wire${i >= r ? " zero" : ""}" d="M100 ${ys[i]}C180 ${ys[i]} 220 ${i < r ? ys[i] : zeroY} 300 ${i < r ? ys[i] : zeroY}"/>`).join("")}
        ${dots(n, 92, "v")}${dots(rows, 308, "u")}
        ${n > r ? `<circle cx="308" cy="${zeroY}" r="5" class="capacity-dot"/><text x="321" y="${zeroY + 4}">0</text>` : ""}
        ${n === 0 ? '<text x="92" y="43" text-anchor="middle">Empty basis</text>' : ""}
        ${rows === 0 ? '<text x="308" y="43" text-anchor="middle">Empty basis</text>' : ""}
      </svg>`;
      const yes = value => `<span class="maps-badge ${value ? "yes" : ""}">${value ? "Yes" : "No"}</span>`;
      root.querySelector("[data-dimension-comparison]").innerHTML = table(["Property", "Can a map have it?", "Does this map have it?"], [
        ["Injective", `${yes(n <= rows)} ${m`n\le m`} required`, `${yes(r === n)} ${m`r=n`} required`],
        ["Surjective", `${yes(rows <= n)} ${m`m\le n`} required`, `${yes(r === rows)} ${m`r=m`} required`],
        ["Bijective", `${yes(n === rows)} ${m`n=m`} required`, `${yes(r === n && r === rows)} ${m`r=n=m`} required`],
      ]) + "<p>Keep both dimensions fixed and lower the rank. Can the answers in the last column change?</p>";
      const a = r > 0 ? "a" : "0", b = r > 1 ? "b" : "0";
      const worked = {
        coordinates: () => m`T(ax+bx^2)=(${a},${b},0,0,0)`,
        matrices: () => m`T(ax+bx^2)=\begin{bmatrix}${a}&${b}\\0&0\end{bmatrix}`,
        polynomials: () => m`T(ax+bx^2)=${["0", "a", "a+bx"][r]}`,
      };
      root.querySelector("[data-dimension-formula]").innerHTML = scenario ? `This map: ${worked[example]()}` :
        `This map keeps the first ${r} basis directions and sends the rest to zero. Try rank zero without changing the dimensions.`;
    }
    select.addEventListener("change", () => {
      dimensions.example = select.value;
      const scenario = dimensionCases[select.value];
      if (scenario) Object.assign(dimensions, { n: 2, m: scenario.size, r: 2 });
      draw();
    });
    sliders.forEach(input => input.addEventListener("input", () => {
      const key = input.dataset.dimension;
      dimensions[key] = Number(input.value);
      if (key !== "r") dimensions.example = "custom";
      dimensions.r = Math.min(dimensions.r, dimensions.n, dimensions.m);
      draw();
    }));
    draw();
  }

  const mapsSection = {
    id: "injective-surjective", title: "Injective and Surjective Maps",
    intro: "Classify functions, build inverses, and use rank and dimension to tell which linear maps are possible.",
    question: `Let ${m`S:\mathbb R^2\to\mathbb R^3`} be injective and ${m`T:\mathbb R^3\to\mathbb R^2`} be surjective. What is the largest possible dimension of ${m`\ker(TS)`}?`,
    hint: `Which vectors in ${m`\operatorname{im}S`} does ${m`T`} send to zero?`,
    answer: n => n === 1,
    why: "S sends the kernel of the composition into the one-dimensional kernel of T. Equality is possible when the image of S contains that line.",
    solution: `1. For example, take ${m`S(x,y)=(x,0,y)`} and ${m`T(u,v,w)=(u,v)`}. Then ${m`TS(x,y)=(x,0)`}, whose kernel is a line.`,
  };

  function mapsMarkup() {
    return `<div class="lesson-panels">
      ${finitePanel()}${linearPanel()}${dimensionPanel()}
      ${card("linear-map-tests", "Two tests for a linear map", `<div class="maps-identities">
        <div><strong>Injective</strong>${m`A:\mathbb R^n\to\mathbb R^m\text{ is injective}\iff\ker A=\{0\}`}</div>
        <div><strong>Surjective</strong>${m`A:\mathbb R^n\to\mathbb R^m\text{ is surjective}\iff R(A)=\mathbb R^m`}</div>
      </div><p>Here ${m`R(A)`} is the range, or column space, of ${m`A`}.</p>`)}
    </div>`;
  }

  function mapsBind(main) {
    bindFinite(main.querySelector("#finite-maps"));
    bindLinear(main.querySelector("#linear-map-lab"));
    bindDimensions(main.querySelector("#map-dimensions"));
  }

  const subspaceMatrix = [[1, 2], [2, 4], [3, 6]];
  const subspaceView = { direction: "forward", angle: 34 };
  const subspacesSection = {
    id: "four-fundamental-subspaces", title: "The Four Fundamental Subspaces",
    intro: "Find the four subspaces from a matrix and its transpose, and see how the two orthogonal complements fit in their ambient spaces.",
    question: `Let ${m`A`} be a ${m`3\times 2`} matrix of rank 1. What is ${m`\dim N(A^{\mathsf T}A)+\dim N(AA^{\mathsf T})`}?`,
    hint: `If ${m`A^{\mathsf T}Ax=0`}, what is ${m`x^{\mathsf T}A^{\mathsf T}Ax`} in terms of the length of ${m`Ax`}?`,
    answer: n => n === 3,
    why: "The two kernels are the same as the kernels of A and its transpose, with dimensions 1 and 2.",
    solution: `3. Since ${m`x^{\mathsf T}A^{\mathsf T}Ax=\lVert Ax\rVert^2`}, we have ${m`N(A^{\mathsf T}A)=N(A)`}. Applying the same argument to ${m`A^{\mathsf T}`} gives ${m`N(AA^{\mathsf T})=N(A^{\mathsf T})`}. Rank–nullity gives ${m`1+2=3`}.`,
  };

  function subspacesMarkup() {
    const vectors = (matrix, letter) => transpose(matrix).map((v, i) =>
      [m`${letter}e_{${i + 1}}`, m`\left(${v.join(",")}\right)`]);
    return `<div class="lesson-panels">
      ${card("subspace-definitions", "Definitions", `<p>Let ${m`A:\mathbb R^n\to\mathbb R^m`} have rank ${m`r`}. The notation ${m`R`} stands for range.</p>
        ${table(["Subspace", "Definition", "Lives in", "Dimension"], [
          [m`N(A)`, `Null space. All ${m`x`} with ${m`Ax=0`}.`, m`\mathbb R^n`, m`n-r`],
          [m`R(A)`, `Column space. All outputs ${m`Ax`}.`, m`\mathbb R^m`, m`r`],
          [m`N(A^{\mathsf T})`, `Left null space. All ${m`y`} with ${m`A^{\mathsf T}y=0`}.`, m`\mathbb R^m`, m`m-r`],
          [m`R(A^{\mathsf T})`, `Row space. The span of the rows of ${m`A`}.`, m`\mathbb R^n`, m`r`],
        ])}`)}
      ${card("subspace-methods", "How to compute", decompositionLesson.subspaceMethods())}
      ${card("subspace-geometry", "Two orthogonal pairs", `
        <div class="maps-subspace-lead"><div>${m`A=${matrixTex(subspaceMatrix)}`}</div>
          <p>This ${m`3\times 2`} matrix has rank 1. Its kernel is a line and its range is only a line in the codomain, so the map is neither injective nor surjective.</p></div>
        <div class="maps-controls">
          <div class="segmented" role="group" aria-label="Show basis vector images">
            <button type="button" data-subspace-direction="forward">Show images under A</button>
            <button type="button" data-subspace-direction="backward">Show images under Aᵀ</button>
          </div>
          ${label('Rotate the 3D view <output data-subspace-angle></output>',
            `<input type="range" min="0" max="360" step="1" value="${subspaceView.angle}" data-subspace-rotate>`)}
        </div>
        <div class="maps-pair">
          ${plot("Domain ℝ²", "spaces-in")}
          <div class="maps-arrows">${mapArrow(m`A`)}${mapArrow(m`A^{\mathsf T}`, true)}</div>
          ${plot("Codomain ℝ³", "spaces-out")}
        </div>
        <div class="maps-subspace-key">
          <div><strong>Domain</strong><span class="maps-blue">${m`N(A)`} (line)</span><span class="maps-green">${m`R(A^{\mathsf T})=N(A)^\perp`} (line)</span></div>
          <div><strong>Codomain</strong><span class="maps-blue">${m`R(A)`} (line)</span><span class="maps-green">${m`N(A^{\mathsf T})=R(A)^\perp`} (plane)</span></div>
        </div>
        <div class="maps-vector-tables">
          ${table(["A maps", "Coordinates"], vectors(subspaceMatrix, "A"))}
          ${table(["Aᵀ maps", "Coordinates"], vectors(transpose(subspaceMatrix), String.raw`A^{\mathsf T}`))}
        </div>`)}
    </div>`;
  }

  function bindSubspaces(main) {
    decompositionLesson.bindSubspaceMethods(main.querySelector("#subspace-methods"), subspaceMatrix);
    const root = main.querySelector("#subspace-geometry");
    const incoming = root.querySelector('[data-map-plot="spaces-in"]');
    const outgoing = root.querySelector('[data-map-plot="spaces-out"]');
    const view = root.querySelector("[data-subspace-rotate]");
    const directions = [...root.querySelectorAll("[data-subspace-direction]")];
    function draw() {
      directions.forEach(button => button.setAttribute("aria-pressed", String(button.dataset.subspaceDirection === subspaceView.direction)));
      root.querySelector("[data-subspace-angle]").value = `${subspaceView.angle}°`;
      const forward = subspaceView.direction === "forward";
      const input = graph({ width: smallWidth, height: smallHeight });
      const output = graph({ width: smallWidth, height: smallHeight, axes: false });
      const { project } = orthographicView(subspaceView.angle * radians);
      const row = [1, 2], nullVector = [-2, 1], column = [1, 2, 3];
      const p = times([2, -1, 0], 1.65);
      const q = times([3, 6, -5], .44);
      const corners = [plus(p, q), plus(p, times(q, -1)), times(plus(p, q), -1), plus(times(p, -1), q)];
      const plane = [...corners, corners[0]].map(project);
      const mapped = transpose(subspaceMatrix);
      const transposed = subspaceMatrix;
      input.fit([[3, 3], ...(forward ? [] : transposed)], 29);
      const outputBasis = basis(3);
      output.fit([...plane, ...mapped.map(project), [2, 2]], 35);

      input.path([times(nullVector, -3), times(nullVector, 3)], blue);
      input.path([times(row, -3), times(row, 3)], teal);
      output.path(plane, "#378c7e", { fill: "#b7eddf88" });
      output.path([times(p, -1), p].map(project), "#75b6a8", { dashed: true });
      output.path([times(q, -1), q].map(project), "#75b6a8", { dashed: true });
      output.path([times(column, -2.5), times(column, 2.5)].map(project), blue);
      input.point(times(nullVector, 1.35), blue, "N(A)");
      input.point(times(row, -1.4), teal, "R(Aᵀ)");
      output.point(project(times(column, -.95)), blue, "R(A)");
      const planeLabel = corners.map(project).reduce((best, point) => point[0] < best[0] ? point : best);
      output.point(planeLabel, teal, "N(Aᵀ)");

      if (forward) {
        basis(2).forEach((v, i) => input.arrow(v, "#596681", "e" + subscript(i + 1)));
        mapped.forEach((v, i) => output.arrow(project(v), blue, "Ae" + subscript(i + 1), null, null, 3, i ? 14 : -10));
      } else {
        outputBasis.forEach((v, i) => output.arrow(project(v), "#596681", "e" + subscript(i + 1), null, null, 2, i === 1 ? 14 : -10));
        transposed.forEach((v, i) => input.arrow(v, teal, "Aᵀe" + subscript(i + 1), null, null, 3, i % 2 ? 10 : -8));
      }
      incoming.innerHTML = input.render();
      outgoing.innerHTML = output.render();
    }
    directions.forEach(button => button.addEventListener("click", () => {
      subspaceView.direction = button.dataset.subspaceDirection;
      draw();
    }));
    view.addEventListener("input", () => {
      subspaceView.angle = Number(view.value);
      draw();
    });
    draw();
  }

  return [
    { section: mapsSection, markup: mapsMarkup, bind: mapsBind },
    { section: subspacesSection, markup: subspacesMarkup, bind: bindSubspaces },
  ];
})();
