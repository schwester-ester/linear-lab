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

  const carousel = content => `<div class="maps-carousel">
    <button type="button" class="icon-button" data-carousel-step="-1" aria-label="Previous example">${icon("left")}</button>
    <div class="maps-carousel-content">${content}</div>
    <button type="button" class="icon-button" data-carousel-step="1" aria-label="Next example">${icon("right")}</button>
  </div>`;

  function bindCarousel(root, count, getIndex, select) {
    root.querySelectorAll("[data-carousel-step]").forEach(button => button.addEventListener("click", () => {
      select((getIndex() + Number(button.dataset.carouselStep) + count) % count);
    }));
  }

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
      <p class="maps-example-number" data-example-number aria-live="polite"></p>
      ${carousel('<svg class="finite-map" viewBox="0 0 470 264" role="group" aria-label="Finite function diagram" data-finite-map></svg>')}
      <fieldset class="maps-classify"><legend>Which properties does this map have?</legend>
        ${["Injective", "Surjective", "Neither"].map((name, i) => `<label><input type="checkbox" data-property="${i}"> ${name}</label>`).join("")}
      </fieldset>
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
    function show() {
      const [injective, surjective] = properties();
      checks.forEach((checkbox, i) => { checkbox.checked = current().choices[i]; });
      const expected = [injective, surjective, !injective && !surjective];
      current().correct = current().choices.every((value, i) => value === expected[i]);
      root.querySelector("[data-example-number]").textContent = `Example ${finiteIndex + 1} of ${finiteCases.length}`;
      inversePanel.hidden = !canDraw();
      const equation = injective && surjective ? m`g\circ f=\operatorname{id}` + " and " + m`f\circ g=\operatorname{id}` :
        injective ? m`g\circ f=\operatorname{id}_{\mathrm{domain}}` : m`f\circ g=\operatorname{id}_{\mathrm{codomain}}`;
      const type = injective && surjective ? "an inverse on both sides" : injective ? "a left inverse" : "a right inverse";
      root.querySelector("[data-inverse-instructions]").innerHTML = `Click and drag to construct <strong>${type}</strong> ${m`g`}. Start at a codomain dot and drop it on a domain dot. You can also select the two dots with Enter or Space. Check ${equation}.`;
      classificationStatus.textContent = current().correct ?
        (canDraw() ? `Correct. ${classification(injective, surjective)}.` : "Correct. Neither property holds, so there is no left or right inverse.") :
        current().choices.some(Boolean) ? "Look again for shared outputs and codomain points without an incoming arrow." : "";
      classificationStatus.classList.toggle("maps-correct", current().correct);
      checkInverse(false);
      draw();
    }
    function assign(i, focus) {
      if (selected === null) return;
      current().inverse[selected] = i;
      selected = null;
      checkInverse(false);
      draw(focus);
    }
    bindCarousel(root, finiteCases.length, () => finiteIndex, index => {
      finiteIndex = index;
      selected = null;
      show();
    });
    checks.forEach((checkbox, i) => checkbox.addEventListener("change", () => {
      const next = current().choices;
      next[i] = checkbox.checked;
      if (checkbox.checked) {
        if (i === 2) next[0] = next[1] = false;
        else next[2] = false;
      }
      selected = null;
      show();
    }));
    function checkInverse(showErrors) {
      const { inverse } = current();
      const { arrows } = example();
      const [left, right] = properties();
      let error = "";
      if (inverse.includes(-1)) error = "Assign one arrow to every codomain point.";
      else if (left && arrows.some((j, i) => inverse[j] !== i)) error = "For a left inverse, follow f then g. Each domain point must return to itself.";
      else if (right && inverse.some((i, j) => arrows[i] !== j)) error = "For a right inverse, follow g then f. Each codomain point must return to itself.";
      inverseStatus.classList.toggle("maps-correct", !error);
      inverseStatus.textContent = error ? (showErrors ? error : "") :
        "Correct. Your inverse returns every point to itself in the required composition.";
    }
    root.querySelector("[data-check-inverse]").addEventListener("click", () => checkInverse(true));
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
    [[1, 0], [0, 1], [.6, .7]],
    [[1, .2, .6], [.2, 1, .7]],
    [[1.4, .4], [-.4, 1.1]],
    [[1, 2], [.5, 1]],
  ];
  let linearIndex = 0;
  const linearStates = mapCases.map(a => ({ n: a[0].length, rows: a.length, matrix: a.map(row => [...row]) }));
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
      <div class="maps-controls">
        ${label("Domain dimension n", '<input type="number" min="0" max="3" step="1" data-linear-size="n">')}
        ${label("Codomain dimension m", '<input type="number" min="0" max="3" step="1" data-linear-size="rows">')}
        <button type="button" class="text-button" data-linear-reset>Reset example</button></div>
      <p>Drag an image of a basis vector or edit its column. In 3D, hold Shift while dragging up or down to change the third coordinate, or edit row 3.</p>
      <p class="maps-example-number" data-example-number aria-live="polite"></p>
      ${carousel(`<div class="maps-pair">
        ${plot("Domain lattice", "linear-in")}<div class="maps-arrows">${mapArrow(m`A`)}</div>${plot("Mapped lattice in the codomain", "linear-out")}
      </div>`)}
      <div class="maps-properties" role="status" data-linear-result></div>
      <div data-linear-matrix></div><p class="maps-status" role="status" data-linear-error></p>`);
  }

  function bindLinear(root) {
    const incoming = root.querySelector('[data-map-plot="linear-in"]');
    const outgoing = root.querySelector('[data-map-plot="linear-out"]');
    const editor = root.querySelector("[data-linear-matrix]");
    const result = root.querySelector("[data-linear-result]");
    const error = root.querySelector("[data-linear-error]");
    const sizes = [...root.querySelectorAll("[data-linear-size]")];
    const current = () => linearStates[linearIndex];
    const a = () => current().matrix;
    const camera = orthographicView(viewAngle);
    const flat = ([x = 0, y = 0]) => [x, y];
    let drag;
    let outputUnit;
    function renderEditor() {
      const { n, rows, matrix: values } = current();
      if (!n || !rows) {
        editor.innerHTML = `<p>Matrix ${m`A`} has size ${m`${rows}\times ${n}`} and no entries. This is the zero map.</p>`;
        return;
      }
      editor.innerHTML = `<fieldset class="maps-matrix"><legend>Matrix ${m`A`}</legend>
        <div class="matrix editable" style="--matrix-size:${values[0].length}">${values.map((row, i) =>
          row.map((value, j) => `<input type="text" inputmode="text" value="${value}" data-r="${i}" data-c="${j}"
            aria-label="A row ${i + 1}, column ${j + 1}">`).join("")).join("")}</div></fieldset>`;
    }
    function draw(focusColumn) {
      const { n, rows } = current();
      const vectors = n && rows ? transpose(a()) : [];
      const inputProject = n === 3 ? camera.project : flat;
      const outputProject = rows === 3 ? camera.project : flat;
      const colors = [blue, violet, teal];
      const left = graph({ width: smallWidth, height: smallHeight, axes: n === 2, unit: 37 });
      const right = graph({ width: smallWidth, height: smallHeight, axes: rows === 2, unit: drag?.unit });
      if (n === 3) drawLattice(left, basis(n), 2, inputProject);
      if (n === 1) left.through([1, 0], "#a0aecb");
      if (n === 0) left.point([0, 0], "#6575a0", "0");
      basis(n).forEach((vector, i) => left.arrow(inputProject(vector), colors[i], "e" + subscript(i + 1)));
      right.fit([...vectors.map(outputProject), [2.5, 2.5]], 36);
      outputUnit = right.unit;
      if (rows === 1) right.through([1, 0], "#a0aecb");
      if (rows === 0 || n === 0) right.point([0, 0], "#6575a0", "0");
      const rank = n && rows ? decompositionLesson.rank(a()) : 0;
      if (rank === 1) {
        const longest = [...vectors].sort((first, second) => length(second) - length(first))[0];
        right.through(outputProject(longest), "#6575c2");
      } else if (rank > 1) drawLattice(right, vectors, 2, outputProject);
      vectors.forEach((vector, i) => right.arrow(outputProject(vector), colors[i], "Ae" + subscript(i + 1),
        String(i), `Image of basis vector ${i + 1}`, 3, i % 2 === 0 ? -11 : 18));
      incoming.innerHTML = left.render();
      outgoing.innerHTML = right.render();
      if (focusColumn !== undefined) outgoing.querySelector(`[data-handle="${focusColumn}"]`)?.focus({ preventScroll: true });
      const property = (name, holds, possible) => `<span class="maps-property${possible ? "" : " impossible"}"
        ${possible ? "" : 'title="Impossible for these dimensions"'}>${name}
        <span class="${holds ? "maps-check" : "maps-cross"}" aria-hidden="true">${holds ? "✓" : "✕"}</span>
        <span class="maps-visually-hidden">${holds ? "yes" : possible ? "no" : "impossible for these dimensions"}</span></span>`;
      const state = `${n},${rows},${rank}`;
      if (result.dataset.state !== state) {
        result.dataset.state = state;
        result.innerHTML = property("Injective", rank === n, n <= rows) + property("Surjective", rank === rows, rows <= n);
      }
    }
    function edited() {
      const badSize = sizes.some(input => input.getAttribute("aria-invalid") === "true");
      const badEntry = editor.querySelector('[aria-invalid="true"]');
      error.textContent = badSize ? "Enter whole dimensions from 0 to 3." :
        badEntry ? "Enter a number from −20 to 20 in each highlighted cell." : "";
      result.hidden = Boolean(badSize || badEntry);
      if (!result.hidden) draw();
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
      for (const field of sizes) {
        field.value = current()[field.dataset.linearSize];
        field.removeAttribute("aria-invalid");
      }
      root.querySelector("[data-example-number]").textContent = `Example ${linearIndex + 1} of ${mapCases.length}`;
      renderEditor();
      edited();
    }
    bindCarousel(root, mapCases.length, () => linearIndex, index => {
      linearIndex = index;
      select();
    });
    root.querySelector("[data-linear-reset]").addEventListener("click", () => {
      const original = mapCases[linearIndex];
      linearStates[linearIndex] = { n: original[0].length, rows: original.length, matrix: original.map(row => [...row]) };
      select();
    });
    for (const input of sizes) {
      input.addEventListener("input", () => {
        const value = input.valueAsNumber;
        const valid = Number.isInteger(value) && value >= 0 && value <= 3;
        input.setAttribute("aria-invalid", String(!valid));
        if (valid) {
          const state = current();
          state[input.dataset.linearSize] = value;
          // Give a newly added third direction a nonzero height in the 3 × 3 case.
          state.matrix = ticks(state.rows).map(i => ticks(state.n).map(j =>
            state.matrix[i]?.[j] ?? Number(state.rows === 3 && state.n === 3 && i === 2 && j === 2)));
          renderEditor();
        }
        edited();
      });
    }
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
      const currentColumn = a().map(row => row[drag.column]);
      const z = currentColumn[2];
      if (z !== undefined && event.shiftKey) {
        const [, projectedY] = camera.project(currentColumn);
        currentColumn[2] += (y - projectedY) / Math.cos(Math.PI / 6);
        setColumn(drag.column, currentColumn, false);
        return;
      }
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
      const movement = event.shiftKey && a().length === 3 ? [0, 0, delta[1]] : delta;
      setColumn(Number(handle), a().map((row, i) => row[handle] + (movement[i] || 0)), true);
    });
    select();
  }

  const dimensions = { n: 2, m: 5, r: 2 };
  const dimensionRange = (key, title) => label(`${title} <output data-dimension-value="${key}"></output>`,
    `<span class="maps-range-track">
      <input type="range" min="0" max="6" step="1" data-dimension="${key}">
      ${key === "r" ? '<span class="maps-rank-limit" aria-hidden="true"></span>' : ""}
    </span>`);

  function dimensionPanel() {
    return card("map-dimensions", "A map can exist without every map having that property", `
      <p>For finite-dimensional spaces, think of the arrows between basis vectors. In this model, each input basis vector goes to a distinct output basis vector or to zero. In general, injectivity asks whether the images of a basis are independent. Surjectivity asks whether they span the codomain.</p>
      <div class="maps-sliders">
        ${dimensionRange("n", "Domain dimension")}
        ${dimensionRange("m", "Codomain dimension")}
        ${dimensionRange("r", "Rank of the map you build")}
      </div>
      <p data-rank-limit></p>
      <div class="maps-dimension-visual">
        <div data-capacity></div>
        <div data-dimension-comparison></div>
      </div>
      `);
  }

  function bindDimensions(root) {
    const sliders = [...root.querySelectorAll("[data-dimension]")];
    const rankSlider = root.querySelector('[data-dimension="r"]');
    function draw() {
      const { n, m: rows, r } = dimensions;
      const limit = Math.min(n, rows);
      rankSlider.setAttribute("aria-valuetext", `Rank ${r}, maximum possible rank ${limit}`);
      rankSlider.parentElement.style.setProperty("--rank-fraction", limit / 6);
      root.querySelector("[data-rank-limit]").textContent = `The red line marks the maximum possible rank, ${limit}.`;
      sliders.forEach(input => {
        input.value = dimensions[input.dataset.dimension];
        root.querySelector(`[data-dimension-value="${input.dataset.dimension}"]`).value = input.value;
      });
      const y = i => 55 + i * 27;
      const zeroY = 225;
      const dots = (count, x, prefix) => ticks(count).map(i =>
        `<circle class="capacity-dot${i < r ? " reached" : ""}" cx="${x}" cy="${y(i)}" r="6"/>
        <text x="${x + (x < 200 ? -15 : 15)}" y="${y(i) + 5}" text-anchor="${x < 200 ? "end" : "start"}">${prefix}${subscript(i + 1)}</text>`).join("");
      root.querySelector("[data-capacity]").innerHTML = `<svg class="finite-map" viewBox="0 0 470 260" role="img"
        aria-label="A rank ${r} map sends ${r} domain basis vectors to distinct codomain basis vectors and the other ${n - r} to zero.">
        <defs><marker id="capacity-arrow" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto">
          <path d="M0 0L8 4L0 8Z" fill="context-stroke"/></marker></defs>
        <rect class="finite-box" x="43" y="33" width="93" height="211" rx="12"/>
        <rect class="finite-box" x="334" y="33" width="93" height="211" rx="12"/>
        <text class="finite-heading" x="90" y="21">Domain basis</text><text class="finite-heading" x="381" y="21">Codomain basis</text>
        ${ticks(n).map(i => {
          const dest = i < r ? y(i) : zeroY;
          return `<path class="capacity-wire${i >= r ? " zero" : ""}" marker-end="url(#capacity-arrow)"
            d="M127 ${y(i)}C195 ${y(i)} 274 ${dest} 343 ${dest}"/>`;
        }).join("")}
        ${dots(n, 117, "v")}${dots(rows, 353, "u")}
        ${n > r ? `<circle cx="353" cy="${zeroY}" r="5" class="capacity-dot"/><text x="371" y="${zeroY + 5}">0</text>` : ""}
        ${n === 0 ? '<text x="90" y="70" text-anchor="middle">Empty basis</text>' : ""}
        ${rows === 0 ? '<text x="381" y="70" text-anchor="middle">Empty basis</text>' : ""}
      </svg>`;
      const yes = value => `<span class="maps-badge ${value ? "yes" : ""}">${value ? "Yes" : "No"}</span>`;
      root.querySelector("[data-dimension-comparison]").innerHTML = table(["Property", "Can a map have it?", "Does this map have it?"], [
        ["Injective", `${yes(n <= rows)} ${m`n\le m`} required`, `${yes(r === n)} ${m`r=n`} required`],
        ["Surjective", `${yes(rows <= n)} ${m`m\le n`} required`, `${yes(r === rows)} ${m`r=m`} required`],
        ["Bijective", `${yes(n === rows)} ${m`n=m`} required`, `${yes(r === n && r === rows)} ${m`r=n=m`} required`],
      ]) + "<p>Keep both dimensions fixed and lower the rank. Can the answers in the last column change?</p>";
    }
    sliders.forEach(input => input.addEventListener("input", () => {
      const key = input.dataset.dimension;
      dimensions[key] = Number(input.value);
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

  const subspaceMatrix = [[0, 0], [0, 0], [1, 2]];
  const subspaceView = { direction: "forward", angle: 34, kernel: [-2, 1], range: [0, 0, 1] };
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
    return `<div class="lesson-panels">
      ${card("subspace-definitions", "Definitions", `<p>Let ${m`A:\mathbb R^n\to\mathbb R^m`} have rank ${m`r`}.</p>
        ${table(["Subspace", "Definition", "Lives in", "Dimension"], [
          [m`N(A)`, `Null space. All ${m`x`} with ${m`Ax=0`}.`, m`\mathbb R^n`, m`n-r`],
          [m`R(A)`, `Column space. All outputs ${m`Ax`}.`, m`\mathbb R^m`, m`r`],
          [m`N(A^{\mathsf T})`, `Left null space. All ${m`y`} with ${m`A^{\mathsf T}y=0`}.`, m`\mathbb R^m`, m`m-r`],
          [m`R(A^{\mathsf T})`, `Row space. The span of the rows of ${m`A`}.`, m`\mathbb R^n`, m`r`],
        ])}`)}
      ${card("subspace-methods", "How to compute", decompositionLesson.subspaceMethods())}
      ${card("subspace-geometry", "Two orthogonal pairs", `
        <p>Drag ${m`N(A)`} in the domain or ${m`R(A)`} in the codomain. Their orthogonal complements and the rank-one matrix update together.</p>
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
        <div class="maps-subspace-lead"><div data-subspace-matrix></div>
          <p>The matrix stays rank 1, so the map is neither injective nor surjective.</p></div>`)}
    </div>`;
  }

  function bindSubspaces(main) {
    decompositionLesson.bindSubspaceMethods(main.querySelector("#subspace-methods"), subspaceMatrix);
    const root = main.querySelector("#subspace-geometry");
    const incoming = root.querySelector('[data-map-plot="spaces-in"]');
    const outgoing = root.querySelector('[data-map-plot="spaces-out"]');
    const view = root.querySelector("[data-subspace-rotate]");
    const directions = [...root.querySelectorAll("[data-subspace-direction]")];
    const camera = () => orthographicView(subspaceView.angle * radians);
    const cross = ([x, y, z], [a, b, c]) => [y * c - z * b, z * a - x * c, x * b - y * a];
    const inputUnit = 34, outputUnit = 34, rangeHandleLength = 2.7;
    function draw(focused) {
      directions.forEach(button => button.setAttribute("aria-pressed", String(button.dataset.subspaceDirection === subspaceView.direction)));
      root.querySelector("[data-subspace-angle]").value = `${subspaceView.angle}°`;
      const forward = subspaceView.direction === "forward";
      const input = graph({ width: smallWidth, height: smallHeight, unit: inputUnit });
      const output = graph({ width: smallWidth, height: smallHeight, unit: outputUnit, axes: false });
      const { project } = camera();
      const { kernel, range } = subspaceView;
      const row = [kernel[1], -kernel[0]];
      const a = range.map(entry => times(row, entry));
      const rounded = a.map(vector => vector.map(entry => Math.round(entry * 100) / 100));
      const approx = a.some((vector, i) => vector.some((entry, j) => Math.abs(entry - rounded[i][j]) > 1e-10));
      root.querySelector("[data-subspace-matrix]").innerHTML = m`A${approx ? "\\approx" : "="}${matrixTex(rounded)}`;

      const reference = basis(3).sort((first, second) =>
        Math.abs(range[first.indexOf(1)]) - Math.abs(range[second.indexOf(1)]))[0];
      const tangent = cross(range, reference);
      const p = times(tangent, 2.05 / length(tangent));
      const q = cross(range, p);
      const corners = [plus(p, q), plus(p, times(q, -1)), times(plus(p, q), -1), plus(times(p, -1), q)];
      const plane = [...corners, corners[0]].map(project);

      input.through(kernel, blue);
      input.through(row, teal);
      output.path(plane, "#378c7e", { fill: "#b7eddf88" });
      output.path([times(p, -1), p].map(project), "#75b6a8", { dashed: true });
      output.path([times(q, -1), q].map(project), "#75b6a8", { dashed: true });
      output.path([times(range, -3.2), times(range, 3.2)].map(project), blue);
      input.point(times(row, -1.22), teal, "R(Aᵀ)");
      const planeLabel = corners.map(project).reduce((best, point) => point[0] < best[0] ? point : best);
      output.point(planeLabel, teal, "N(Aᵀ)");

      if (forward) {
        basis(2).forEach((v, i) => input.arrow(v, "#596681", "e" + subscript(i + 1)));
        transpose(a).forEach((v, i) => output.arrow(project(v), blue, "Ae" + subscript(i + 1), null, null, 3, i ? -12 : 10));
      } else {
        basis(3).forEach((v, i) => output.arrow(project(v), "#596681", "e" + subscript(i + 1), null, null, 2, i === 1 ? 14 : -10));
        a.forEach((v, i) => input.arrow(v, teal, "Aᵀe" + subscript(i + 1), null, null, 3, i % 2 ? 10 : -8));
      }
      input.arrow(kernel, blue, "N(A)", "kernel", "Rotate the kernel");
      output.arrow(project(times(range, rangeHandleLength)), blue, "R(A)", "range", "Rotate the range");
      incoming.innerHTML = input.render();
      outgoing.innerHTML = output.render();
      if (focused) root.querySelector(`[data-handle="${focused}"]`)?.focus({ preventScroll: true });
    }

    function move(key, point, focus) {
      if (key === "kernel") {
        if (length(point) < .04) return;
        subspaceView.kernel = times(point, Math.sqrt(5) / length(point));
      } else {
        const view = camera();
        const screen = times(point, 1 / rangeHandleLength);
        const radius = length(screen);
        const [x, y] = radius > 1 ? times(screen, 1 / radius) : screen;
        const side = Math.sign(view.depth(subspaceView.range)) || 1;
        const depth = side * Math.sqrt(Math.max(0, 1 - x * x - y * y));
        subspaceView.range = basis(3).map(axis => {
          const [u, v] = view.project(axis);
          return x * u + y * v + depth * view.depth(axis);
        });
      }
      draw(focus ? key : undefined);
    }

    for (const [svg, unit] of [[incoming, inputUnit], [outgoing, outputUnit]]) {
      let drag;
      svg.addEventListener("pointerdown", event => {
        const handle = event.target.closest("[data-handle]");
        if (!handle || drag || event.button !== 0) return;
        drag = { id: event.pointerId, key: handle.dataset.handle };
        svg.setPointerCapture(drag.id);
      });
      svg.addEventListener("pointermove", event => {
        if (event.pointerId !== drag?.id) return;
        const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse());
        move(drag.key, [(point.x - smallWidth / 2) / unit, (smallHeight / 2 - point.y) / unit]);
      });
      for (const type of ["pointerup", "pointercancel", "lostpointercapture"]) {
        svg.addEventListener(type, event => { if (event.pointerId === drag?.id) drag = null; });
      }
      svg.addEventListener("keydown", event => {
        const key = event.target.dataset.handle;
        const delta = { ArrowLeft: [-.18, 0], ArrowRight: [.18, 0], ArrowDown: [0, -.18], ArrowUp: [0, .18] }[event.key];
        if (!key || !delta) return;
        event.preventDefault();
        const point = key === "kernel" ? subspaceView.kernel : camera().project(times(subspaceView.range, rangeHandleLength));
        move(key, plus(point, delta), true);
      });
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
