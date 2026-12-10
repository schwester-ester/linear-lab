"use strict";

const pcaLesson = (() => {
  const { centerColumns, twoColumnSvd, tableMatrix, tex } = decompositionLesson;
  const m = (strings, ...values) => tex(String.raw(strings, ...values));
  const section = {
    id: "principal-component-analysis", title: "Principal Component Analysis",
    intro: "Principal component analysis (PCA) finds directions that capture the spread of a data set. Project four points onto a line through their mean and rotate the line to see where the projected points spread out most.",
    question: "A centered data matrix has five observations and singular values 6 and 2. What is the sample variance along the first principal component?",
    answer: n => n === 9,
    hint: "Square the larger singular value and divide by the number of observations minus one.",
    why: "The first principal component uses the larger singular value.",
    solution: "9. The first principal component has sample variance 6² / (5 − 1) = 9.",
  };

  const example = [[-3, -2], [-2, -3], [2, 3], [3, 2]];
  const inputLimit = 1e6;
  const matrixText = value => Number(value.toPrecision(6));
  let data = example;
  let angle = 0;

  function markup() {
    return `<section class="card lab" aria-labelledby="pca-lab-title">
      <div class="lab-header">
        <div class="heading-group"><span class="heading-icon">${icon("grid")}</span><h2 id="pca-lab-title">Find the direction of maximum variation</h2></div>
        <button class="text-button" type="button" data-pca-reset>${icon("reset")} Reset example</button>
      </div>
      <div class="maps-body pca-body">
        <div class="pca-explorer">
          <figure class="plot-cell">
            <svg class="plot" viewBox="0 0 440 310" role="img" aria-label="Centered data and their perpendicular projections onto the trial direction" data-pca-plot></svg>
            <figcaption class="plot-caption legend">
              <span><i style="--swatch:var(--blue)"></i>Data points</span>
              <span><i style="--swatch:var(--teal)"></i>Trial line and projections</span>
              <span><i style="--swatch:var(--violet)"></i>PC1 (dashed)</span>
            </figcaption>
          </figure>
          <div class="pca-direction">
            <label class="control"><span>Trial direction <output for="pca-angle"></output></span>
              <input id="pca-angle" type="range" min="0" max="180" step="any" value="0">
            </label>
            <div class="maps-actions">
              <button type="button" class="text-button" data-pca-component="0">Align with PC1</button>
              <button type="button" class="text-button" data-pca-component="1">Align with PC2</button>
            </div>
            <p>Drop each point perpendicularly onto the green line. Rotating the line changes how far the projections lie from the origin.</p>
            <div class="pca-variance" data-pca-variance aria-live="polite"></div>
            <p data-pca-explained></p>
          </div>
        </div>
        <div class="pca-editors">
          <form data-pca-edit="data" aria-label="Edit centered data">
            <div data-pca-matrices></div>
            <button class="text-button" type="submit">Update data</button>
          </form>
          <span class="pca-equals" aria-hidden="true">=</span>
          <form data-pca-edit="factors" aria-label="Edit SVD factors">
            <div class="pca-factors" data-pca-matrices></div>
            <button class="text-button" type="submit">Apply factor edits</button>
          </form>
        </div>
        <p role="status" class="decomp-error" data-pca-status></p>
        <p>Each row of ${m`X`} is a point and each column is a feature. Updating the data subtracts each column’s mean, keeping the cloud centered at the origin. Applying factor edits multiplies the edited matrices, centers the resulting data, and computes its SVD again.</p>
        <details class="maps-disclosure" open>
          <summary>Why the SVD finds PC1</summary>
          <p>For a unit direction ${m`v`}, the entries of ${m`Xv`} are the signed distances of the projected points from the origin. These scores have mean zero, so their sample variance is ${m`\lVert Xv\rVert^2/(n-1)`}, where ${m`n`} is the number of points.</p>
          <p>Write the thin SVD as ${m`X=U\Sigma V^{\mathsf T}`}. The two rows of ${m`V^{\mathsf T}`} give the directions ${m`v_1`} and ${m`v_2`}. Along them, the variances are ${m`\sigma_1^2/(n-1)`} and ${m`\sigma_2^2/(n-1)`}. Any unit direction ${m`v=c_1v_1+c_2v_2`} has variance ${m`(c_1^2\sigma_1^2+c_2^2\sigma_2^2)/(n-1)`}. Since ${m`c_1^2+c_2^2=1`} and ${m`\sigma_1\ge\sigma_2`}, the largest variance is reached along ${m`v_1`}.</p>
        </details>
      </div>
    </section>`;
  }

  function drawPlot(svg, direction, pc1, scores) {
    const g = graph({ width: 440, height: 310 });
    const radius = Math.max(...data.map(point => Math.hypot(...point)));
    g.fit([[radius, radius]]);
    const along = (vector, distance) => vector.map(value => value * distance);
    const lineEnd = 146 / g.unit;
    g.path([along(direction, -lineEnd), along(direction, lineEnd)], teal);
    g.path([along(pc1, -lineEnd), along(pc1, lineEnd)], violet, { dashed: true });
    const projections = scores.map(score => along(direction, score));
    data.forEach((point, i) => g.path([point, projections[i]], "#a1abc2", { dashed: true }));
    data.forEach(point => g.point(point, blue));
    projections.forEach(point => g.point(point, teal, "", 3.5));
    svg.innerHTML = g.render();
  }

  function bind(root) {
    const svg = root.querySelector("[data-pca-plot]");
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
      drawPlot(svg, direction, pc1, scores);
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
      Object.assign(current, { x: data, u: u.map(row => row.slice(0, 2)), s: s.slice(0, 2), vt });
      const editor = (label, symbol, key) =>
        tableMatrix(label, symbol, current[key].map(row => row.map(matrixText)), { edit: key });
      forms[0].querySelector("[data-pca-matrices]").innerHTML = editor("Centered data", "X", "x");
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
      const next = centerColumns(edited.x ?? multiply(multiply(edited.u, edited.s), edited.vt));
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
      angle = 0;
      status.textContent = "";
      refresh();
    });
    refresh();
  }

  return { section, markup, bind };
})();
