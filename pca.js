"use strict";

const pcaLesson = (() => {
  const { centerColumns, twoColumnSvd, tableMatrix, tex } = decompositionLesson;
  const m = (strings, ...values) => tex(String.raw(strings, ...values));
  const section = {
    id: "principal-component-analysis", title: "Principal Component Analysis",
    intro: "Find the direction in which five students’ quiz grades spread out most.",
    question: "A centered data matrix has five observations and singular values 6 and 2. What is the sample variance along the first principal component?",
    answer: n => n === 9,
    hint: "Square the larger singular value and divide by the number of observations minus one.",
    why: "The first principal component uses the larger singular value.",
    solution: "9. The first principal component has sample variance 6² / (5 − 1) = 9.",
  };

  const quizMeans = [82, 88];
  const example = [[-7, -5], [-3, -3], [1, -2], [2, 4], [7, 6]];
  const startingAngle = 20;
  const inputLimit = 1e6;
  const matrixText = value => Number(value.toPrecision(6));
  let data = example;
  let angle = startingAngle;

  function markup() {
    return `<section class="card lab" aria-labelledby="pca-lab-title">
      <div class="lab-header">
        <div class="heading-group"><span class="heading-icon">${icon("grid")}</span><h2 id="pca-lab-title">Find the direction of maximum variation</h2></div>
        <button class="text-button" type="button" data-pca-reset>${icon("reset")} Reset example</button>
      </div>
      <div class="maps-body pca-body">
        <p><strong>Trial line.</strong> Use the slider to choose a direction ${m`v`} for the green line through the averages. The green dots are the closest points on that line to each student’s grades. Rotate the line to compare how spread out those projections are.</p>
        <p><strong>${m`v_1`} points in the direction where the projections are most scattered, with the largest squared distances from 0 on average.</strong></p>
        <div class="pca-explorer">
          <figure class="plot-cell">
            <svg class="plot" viewBox="0 0 440 310" role="img" aria-label="Five students’ quiz grades, the quiz average lines, the trial line, and the first principal direction" data-pca-plot></svg>
            <figcaption class="plot-caption legend">
              <span><i style="--swatch:var(--blue)"></i>Five students</span>
              <span><i style="--swatch:var(--teal)"></i>Trial line and projections</span>
              <span><i style="--swatch:var(--violet)"></i>First principal direction</span>
            </figcaption>
            <p class="pca-association" data-pca-association></p>
          </figure>
          <div class="pca-direction">
            <label class="control"><span>Trial direction <output for="pca-angle"></output></span>
              <input id="pca-angle" type="range" min="0" max="180" step="any" value="${startingAngle}">
            </label>
            <div class="maps-actions">
              <button type="button" class="text-button" data-pca-component="0">Align with PC1</button>
              <button type="button" class="text-button" data-pca-component="1">Align with PC2</button>
            </div>
            <p data-pca-direction-note></p>
            <p class="pca-aligned" data-pca-aligned role="status" hidden>Aligned with ${m`v_1`}!</p>
            <p>When the purple direction ${m`v_1`} rises to the right and students cluster near it, students to the right of the Test 1 average tend to be above the Test 2 average too.</p>
            <svg class="pca-score-strip" viewBox="0 0 440 86" role="img" data-pca-scores></svg>
            <p><strong>Sample variance</strong> = sum of squared scores ÷ ${m`(n-1)`}, where ${m`n`} is the number of students.</p>
            <div class="pca-variance" data-pca-variance aria-live="polite"></div>
            <p data-pca-explained></p>
          </div>
        </div>
        <div class="pca-editors">
          <form data-pca-edit="data" aria-label="Edit grade matrix A">
            <div data-pca-matrices></div>
            <button class="text-button" type="submit">Center and update grades</button>
          </form>
          <span class="pca-equals" aria-hidden="true">=</span>
          <form data-pca-edit="factors" aria-label="Edit SVD factors">
            <div class="pca-factors" data-pca-matrices></div>
            <button class="text-button" type="submit">Apply factor edits</button>
          </form>
        </div>
        <p>Matrix ${m`A`} stores each grade’s difference from its test average.</p>
        <p role="status" class="decomp-error" data-pca-status></p>
      </div>
    </section>`;
  }

  function drawPlot(svg, direction, pc1, scores, radius, aligned) {
    const g = graph({ width: 440, height: 310, axisLabels: ["Test 1", "Test 2"], tickOffsets: quizMeans });
    g.fit([[radius, radius]]);
    const along = (vector, distance) => vector.map(value => value * distance);
    const lineEnd = 146 / g.unit;
    if (aligned) g.glow(pc1);
    g.path([along(direction, -lineEnd), along(direction, lineEnd)], teal);
    if (!aligned) g.path([along(pc1, -lineEnd), along(pc1, lineEnd)], "#ada1dc", { dashed: true });
    const projections = scores.map(score => along(direction, score));
    data.forEach((point, i) => g.path([point, projections[i]], "#bdc6d9", { dashed: true }));
    if (!aligned) g.arrow(along(direction, 62 / g.unit), teal, "v", null, null, 3, 16);
    const arrowLength = 92;
    g.arrow(along(pc1, arrowLength / g.unit), violet, "", null, null, 5);
    data.forEach((point, i) => g.point(point, blue, "S" + (i + 1), 4));
    projections.forEach(point => g.point(point, teal, "", 3));
    svg.innerHTML = `<rect class="pca-above-both" x="220" y="0" width="220" height="155"/>
      <rect class="pca-above-one" x="220" y="155" width="220" height="155"/>
      ${g.render()}
      <text class="pca-pc1-label" x="${228 + arrowLength * pc1[0]}" y="${146 - arrowLength * pc1[1]}">v₁</text>
      <text class="pca-region-label" x="428" y="31" text-anchor="end">Above both averages</text>
      <text class="pca-region-label" x="428" y="298" text-anchor="end">Above Test 1 only</text>`;
  }

  function drawScores(svg, scores, radius) {
    const position = score => 220 + 166 * score / (radius || 1);
    const sample = scores.reduce((best, score) => Math.abs(score) >= Math.abs(best) ? score : best, 0);
    const tip = position(sample);
    svg.setAttribute("aria-label", `Projected scores: ${scores.map(fmt).join(", ")}. Each score is measured from zero.`);
    svg.innerHTML = `<text x="220" y="17" text-anchor="middle">Projected scores</text>
      <path class="pca-score-axis" d="M30 34H410 M220 29v11"/>
      ${scores.map(score => `<circle cx="${position(score)}" cy="34" r="5"/>`).join("")}
      <text x="220" y="51" text-anchor="middle">0</text>
      ${Math.abs(tip - 220) > 1 ? `<path class="pca-score-distance" d="M220 58v8H${tip}v-8"/>
        <text x="${(220 + tip) / 2}" y="82" text-anchor="middle">One score from 0</text>` : ""}`;
  }

  function bind(root) {
    const svg = root.querySelector("[data-pca-plot]");
    const scoreStrip = root.querySelector("[data-pca-scores]");
    const association = root.querySelector("[data-pca-association]");
    const directionNote = root.querySelector("[data-pca-direction-note]");
    const alignedNote = root.querySelector("[data-pca-aligned]");
    const slider = root.querySelector("#pca-angle");
    const angleOutput = root.querySelector("output[for=pca-angle]");
    const variance = root.querySelector("[data-pca-variance]");
    const explained = root.querySelector("[data-pca-explained]");
    const status = root.querySelector("[data-pca-status]");
    const forms = Array.from(root.querySelectorAll("[data-pca-edit]"));
    const current = {};
    let decomposition;

    function draw() {
      const { vt: [pc1], sigma } = decomposition;
      const direction = [Math.cos(angle * radians), Math.sin(angle * radians)];
      const scores = apply(data, direction);
      const trial = scores.reduce((sum, score) => sum + score ** 2, 0) / (data.length - 1);
      const [maximum, minimum] = sigma.map(value => value ** 2 / (data.length - 1));
      const total = maximum + minimum;
      slider.value = angle;
      angleOutput.value = `${fmt(angle)}°`;
      const components = m`v\approx(${direction.map(value => Number(value.toFixed(3))).join(",")})`;
      directionNote.innerHTML = `${components}. ${direction.every(value => value > 1e-10) ?
        "Both entries are positive, so following the green arrow moves right and up." :
        "The entries show how far the arrow moves horizontally and vertically."}`;
      const radius = Math.max(...data.map(point => Math.hypot(...point)));
      const alignment = Math.abs(direction[0] * pc1[0] + direction[1] * pc1[1]);
      const aligned = maximum > 0 && alignment >= Math.cos(2 * radians);
      alignedNote.hidden = !aligned;
      drawPlot(svg, direction, pc1, scores, radius, aligned);
      drawScores(scoreStrip, scores, radius);
      const aboveQuiz1 = data.filter(([x]) => x > 0);
      const aboveBoth = aboveQuiz1.filter(([, y]) => y > 0).length;
      association.textContent = aboveQuiz1.length ?
        `${aboveBoth} of the ${aboveQuiz1.length} students to the right of the dashed Test 1 average line are also above the dashed Test 2 average line.` :
        "No students scored above average on Test 1.";
      const row = (label, value, color) => `<div><span>${label}</span><strong>${fmt(value)}</strong>
        <div class="pca-variance-track" aria-hidden="true"><span style="width:${maximum ? Math.min(100, 100 * value / maximum) : 0}%;background:${color}"></span></div></div>`;
      variance.innerHTML = row("Trial sample variance", trial, teal) + row("PC1 sample variance", maximum, violet);
      explained.textContent = !total ? "All points coincide at the origin. Every direction has zero variance."
        : maximum - minimum <= maximum * 1e-12 ? "Every direction has the same variance. Any direction can be PC1."
        : `PC1 captures ${fmt(100 * maximum / total)}% of the total variance.`;
    }

    function refresh() {
      decomposition = twoColumnSvd(data);
      const { u, s, vt } = decomposition;
      Object.assign(current, { a: data, u: u.map(row => row.slice(0, 2)), s: s.slice(0, 2), vt });
      const editor = (label, symbol, key) =>
        tableMatrix(label, symbol, current[key].map(row => row.map(matrixText)), { edit: key });
      forms[0].querySelector("[data-pca-matrices]").innerHTML = editor("Centered grades", "A", "a");
      forms[1].querySelector("[data-pca-matrices]").innerHTML =
        editor("Left singular vectors", "U", "u") + editor("Singular values", "\\Sigma", "s") +
        editor("Principal directions", "V^{\\mathsf T}", "vt");
      draw();
    }

    function update(event) {
      event.preventDefault();
      const entries = event.currentTarget.querySelectorAll("[data-entry]");
      const edited = {};
      let invalid;
      entries.forEach(entry => {
        const { entry: key, i, j } = entry.dataset;
        edited[key] ??= current[key].map(row => row.slice());
        const unchanged = entry.value === entry.defaultValue;
        const value = unchanged ? current[key][i][j] : inputNumber(entry.value);
        const valid = unchanged || (Number.isFinite(value) && Math.abs(value) <= inputLimit);
        if (valid) entry.removeAttribute("aria-invalid");
        else entry.setAttribute("aria-invalid", "true");
        if (!valid) invalid ??= entry;
        edited[key][i][j] = value;
      });
      if (invalid) {
        status.textContent = "Enter a number between −1,000,000 and 1,000,000 in each cell.";
        invalid.focus();
        return;
      }
      const next = centerColumns(edited.a ?? multiply(multiply(edited.u, edited.s), edited.vt));
      if (next.some(row => row.some(value => Math.abs(value) > inputLimit))) {
        status.textContent = "Use smaller entries so the centered data stay between −1,000,000 and 1,000,000.";
        return;
      }
      data = next;
      status.textContent = "";
      refresh();
    }

    forms.forEach(form => form.addEventListener("submit", update));
    slider.addEventListener("input", () => {
      angle = Number(slider.value);
      draw();
    });
    root.querySelectorAll("[data-pca-component]").forEach(button => button.addEventListener("click", () => {
      const [x, y] = decomposition.vt[Number(button.dataset.pcaComponent)];
      angle = (Math.atan2(y, x) / radians + 180) % 180;
      draw();
    }));
    root.querySelector("[data-pca-reset]").addEventListener("click", () => {
      data = example;
      angle = startingAngle;
      status.textContent = "";
      refresh();
    });
    refresh();
  }

  return { section, markup, bind };
})();
