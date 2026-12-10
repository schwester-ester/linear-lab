"use strict";

const icons = {
  grid: '<rect x="3" y="3" width="18" height="18" rx="2"/><path d="M3 9h18M3 15h18M9 3v18m6-18v18"/>',
  challenge: '<path d="m13 2-9 12h7l-1 8 10-12h-7l1-8z"/>',
  reset: '<path d="M3 12a9 9 0 1 1 2.5 6M3 5v7h7"/>',
  right: '<path d="m9 6 6 6-6 6"/>',
  left: '<path d="m15 6-6 6 6 6"/>',
  cursor: '<path d="m4 3 15 9-7 1-3 7L4 3z"/>',
  check: '<path d="m5 12 4 4L19 6"/>',
  menu: '<path d="M4 6h16M4 12h16M4 18h16"/>',
};
const icon = (name, extra = "") => `<svg class="icon ${extra}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${icons[name]}</svg>`;
const blue = "#4149d8";
const violet = "#8351d5";
const teal = "#087f75";
const identity = [[1, 0], [0, 1]];
const multiply = (a, b) => a.map(row =>
  b[0].map((_, j) => row.reduce((sum, value, i) => sum + value * b[i][j], 0)));
const scale = (a, s) => a.map(row => row.map(x => x * s));
const add = (a, b) => a.map((row, i) => row.map((x, j) => x + b[i][j]));
const apply = (a, [x, y]) => a.map(row => row[0] * x + row[1] * y);
const det = ([[a, b], [c, d]]) => a * d - b * c;
const trace = a => a[0][0] + a[1][1];
const inverse = a => scale([[a[1][1], -a[0][1]], [-a[1][0], a[0][0]]], 1 / det(a));
const transpose = a => a[0].map((_, i) => a.map(row => row[i]));
const inOrthogonalBasis = (a, q) => multiply(multiply(transpose(q), a), q);
const radians = Math.PI / 180;
const columns = (...vectors) => transpose(vectors);
const rotation = t => [[Math.cos(t), -Math.sin(t)], [Math.sin(t), Math.cos(t)]];
const diagonal = (a, b) => [[a, 0], [0, b]];
const power = (a, n) => {
  let result = identity;
  for (let i = 0; i < n; i++) result = multiply(result, a);
  return result;
};
const fmt = n => Math.abs(n) >= 1e5 || (Math.abs(n) > 1e-12 && Math.abs(n) < .005)
  ? n.toExponential(2) : String(Number(n.toFixed(2)));
function svd(a) {
  const [[p, q], [, r]] = multiply(transpose(a), a);
  const v = rotation(Math.atan2(2 * q, p - r) / 2);
  const u1raw = apply(a, [v[0][0], v[1][0]]);
  const u2raw = apply(a, [v[0][1], v[1][1]]);
  const sigma = [Math.hypot(...u1raw), Math.hypot(...u2raw)];
  const u1 = sigma[0] > 1e-9 ? u1raw.map(x => x / sigma[0]) : [1, 0];
  const u2 = sigma[1] > 1e-9 ? u2raw.map(x => x / sigma[1]) : [-u1[1], u1[0]];
  return { v, u: columns(u1, u2), sigma };
}


const eigenPresets = [[[1.15, .45], [.45, 1.15]], [[1, .8], [0, 1]], rotation(Math.PI / 3)];
const powerPresets = [diagonal(.82, .47), diagonal(1.13, .57), diagonal(-.87, .51)];
const flowPresets = [[[0, -1], [1, 0]], [[0, .55], [0, 0]], diagonal(-.65, -.35)];
const defaultBasis = [[1.25, -.55], [.35, 1.1]];
const defaultMatrices = () => ({
  a: [[1.2, .7], [.3, .8]], vBasis: defaultBasis, uBasis: defaultBasis,
  eigen: eigenPresets[0], step: powerPresets[0], generator: flowPresets[0],
  jordan: [[.82, .5], [0, .82]], svd: [[1.35, .55], [.65, 1.1]],
  polynomial: [[1, .75], [.3, .65]], area: [[1.45, .55], [.25, 1.15]],
  volume: [[1.25, .15, .2], [.3, 1.1, -.1], [.15, .25, 1.25]],
  orthogonal: [[1.3, .45], [.45, .8]], orthogonal3D: [[1.4, .35, 0], [.35, .85, .25], [0, .25, 1.1]],
  case0: [[1.25, -.7], [.6, 1.15]], case1: [[1.25, -.7], [.6, 1.15]],
});
const defaults = () => ({
  matrices: defaultMatrices(), v: [1.25, 1], mode: 0, n: 4, t: 1.6, azimuth: 32, example: 0,
  angle: 0, basisScale: 1, basisX: 20, basisY: 25, basisZ: 32, showStandardLattice: false, linkBases: true,
});
const near = (a, b, tolerance = 1e-8) => Math.abs(a - b) <= tolerance;
const matrixNear = (a, b, tolerance) => a.every((row, i) => row.every((n, j) => near(n, b[i][j], tolerance)));
const invertible = m => Math.abs(det(m)) > 1e-10 * Math.max(...m.flat().map(Math.abs)) ** 2;
const vectorColumn = (m, i) => m.map(row => row[i]);
const withColumn = (m, i, vector) => m.map((row, j) => row.map((n, k) => k === i ? vector[j] : n));
const det3 = ([a, b, c]) => a[0] * (b[1] * c[2] - b[2] * c[1])
  - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);

function exponential(a, t) {
  const norm = Math.abs(t) * Math.max(...a.map(row => row.reduce((sum, n) => sum + Math.abs(n), 0)));
  const squarings = Math.max(0, Math.ceil(Math.log2(norm)));
  const small = scale(a, t / 2 ** squarings);
  let term = identity;
  let result = identity;
  for (let i = 1; i <= 16; i++) {
    term = scale(multiply(term, small), 1 / i);
    result = add(result, term);
  }
  for (let i = 0; i < squarings; i++) result = multiply(result, result);
  return result;
}

function realEigenlines(a) {
  const size = Math.max(...a.flat().map(Math.abs));
  if (!size) return { all: true, lines: [] };
  const normalized = scale(a, 1 / size);
  const [[p, q], [r, s]] = normalized;
  if (Math.max(Math.abs(p - s), Math.abs(q), Math.abs(r)) < 1e-10) return { all: true, lines: [] };
  const discriminant = (p - s) ** 2 + 4 * q * r;
  if (discriminant < -1e-12) return { all: false, lines: [] };
  const mean = (p + s) / 2;
  const gap = Math.sqrt(Math.max(0, discriminant)) / 2;
  const roots = gap > 1e-7 ? [mean + gap, mean - gap] : [mean];
  const lines = roots.map(root => {
    const rows = [[p - root, q], [r, s - root]];
    const [x, y] = Math.hypot(...rows[0]) >= Math.hypot(...rows[1]) ? rows[0] : rows[1];
    const length = Math.hypot(x, y);
    return { direction: [-y / length, x / length], value: root * size };
  });
  return { all: false, lines };
}

function selectedMatrix(s, key, presets) {
  return presets[s.mode] || s.matrices[key];
}

const endBasis = (a, v) => invertible(v) ? multiply(multiply(inverse(v), a), v) : null;

const customLessons = [decompositionLesson, ...linearMapLessons, pcaLesson];
const sections = [
  {
    id: "change-of-basis", title: "Change of Basis",
    intro: "The same map can have different matrices when its input and output use different coordinates. Drag the column vectors to compare the two routes and see why UA = BV.",
    lab: "Changing the coordinates of a linear transformation", diagram: "general", draw: drawDiagram,
    question: "Suppose A and the output change-of-coordinates matrix U are both the 2 × 2 identity matrix. Find a 2 × 2 matrix B that leaves the first standard basis vector e₁ = (1, 0) unchanged. In the diagram, BV = UA. Your B must give an input change-of-coordinates matrix V with positive determinant (so it preserves orientation) and V ≠ I. Enter only B.",
    answer: a => det(a) > 0 && near(a[0][0], 1) && near(a[1][0], 0) && !matrixNear(a, identity),
    kind: "matrix",
    why: "With A = U = I, the diagram gives BV = I, so V = B⁻¹. Your B leaves e₁ unchanged, and its inverse has positive determinant and differs from I.",
    hint: "With A and U set to I, the bottom route must undo V. Look for a shear or a stretch that leaves e₁ in place.",
    solution: "One example is B = [[1, 1], [0, 1]]. It fixes e₁, and V = B⁻¹ = [[1, −1], [0, 1]] has determinant 1 and differs from I.",
  },
  {
    id: "eigenvectors", title: "Eigenvectors and Diagonalization",
    intro: "An eigenvector is a nonzero vector whose image is a scalar multiple of itself. Drag v to discover the eigenlines, or choose Custom to see how a different matrix changes them.",
    lab: "Find the invariant lines",
    question: "For each example, decide whether A is diagonalizable and give the algebraic and geometric multiplicities of each listed eigenvalue. Use the diagrams to find a diagonalizing basis wherever possible.",
    kind: "eigen-examples",
    why: "Example 1 has two independent eigenvectors. Example 2 has one eigenline for a double root, so it cannot supply both basis vectors.",
    hint: "Algebraic multiplicity counts occurrences as a root. Geometric multiplicity counts independent eigenvectors for that root.",
    solution: "Example 1 is diagonalizable. Both multiplicities are 1 for each eigenvalue, and one basis is V = [[1, −13/19], [0, 1]]. Example 2 has algebraic multiplicity 2 and geometric multiplicity 1 for λ = 1, so it is not diagonalizable.",
    controls: [{ values: ["Two eigenlines", "One eigenline", "Rotation", "Custom"] }],
    draw(s, g) {
      const a = selectedMatrix(s, "eigen", eigenPresets);
      const image = apply(a, s.v);
      const { all, lines } = realEigenlines(a);
      g.fit([s.v, image]);
      const length = Math.hypot(...s.v);
      const match = length > .02 && (all ? { direction: s.v, value: a[0][0] } :
        lines.find(({ direction }) => Math.abs(det(columns(direction, s.v))) / length < .035));
      if (match) g.glow(match.direction);
      g.arrow(image, violet, "Av");
      g.arrow(s.v, blue, "v", "v", "Input vector");
      return {
        readout: matrix("Transformation", "A", a, false, "eigen") +
          note(match ? `<strong>Eigenline found.</strong> Its eigenvalue is ${fmt(match.value)}.` :
            "Move v around the origin. An eigenline lights up when you reach it."),
        legend: [["Input v", blue], ["Image Av", violet], ...(match ? [["Eigenline found", "#246cf2"]] : [])],
      };
    },
  },
  {
    id: "matrix-powers", title: "Matrix powers",
    intro: "Each step multiplies the current vector by A, so xₙ = Aⁿx₀. Drag x₀ and scrub n to compare decay, growth, and sign flips.",
    lab: "Follow the iterates",
    question: "Give a real 2 × 2 matrix A with no real eigenvectors for which A¹⁰⁰ = I but A⁵⁰ ≠ I.",
    kind: "matrix", calculator: true,
    answer: a => trace(a) ** 2 - 4 * det(a) < 0 && matrixNear(power(a, 100), identity, .002) &&
      !matrixNear(power(a, 50), identity, .01),
    why: "A rotation can return every vector to its starting point on step 100 while step 50 still takes it somewhere else.",
    hint: "Think of a rotation whose cycle length divides 100. A half-turn after 50 steps would work.",
    solution: "Take θ = π/50 and use A = [[cos(θ), −sin(θ)], [sin(θ), cos(θ)]]. After 100 applications the angle is 2π, a full turn. After 50 it is π, a half-turn.",
    controls: [{ values: ["Decay", "Growth", "Sign flip", "Custom"] }, { key: "n", label: "Applications n", min: 0, max: 12, step: 1 }],
    draw(s, g) {
      const a = selectedMatrix(s, "step", powerPresets);
      const points = [s.v];
      for (let i = 0; i < s.n; i++) points.push(apply(a, points.at(-1)));
      g.fit(points);
      if (s.mode < 3) {
        g.through([1, 0], teal);
        g.through([0, 1], teal);
      }
      g.path(points, violet, { dots: true });
      if (s.n) g.arrow(points.at(-1), violet, "x" + subscript(s.n));
      g.arrow(s.v, blue, "x₀", "v", "Starting vector");
      return {
        readout: matrix("One step", "A", a, false, "step") + note([
          "Both components shrink. The horizontal one fades more slowly.",
          "The horizontal component grows. The vertical component shrinks.",
          "The horizontal component flips sign at every step.",
          "Try a quarter-turn or a shear and compare successive iterates.",
        ][s.mode]),
        legend: [["Starting vector", blue], ["Successive iterates", violet], ...(s.mode < 3 ? [["Eigenlines", teal]] : [])],
      };
    },
  },
  {
    id: "jordan-form", title: "Jordan Normal Form",
    intro: "A Jordan block adds a shear to repeated scaling, even when it has the same eigenvalues as a diagonal map. Drag v and scrub n to compare their iterates.",
    lab: "Compare repeated eigenvalues",
    question: "A matrix has only eigenvalue 2, with algebraic multiplicity 7 and a 3-dimensional eigenspace. The largest Jordan block has size 3. What is the maximum number of size-three blocks it can have?",
    answer: n => n === 2,
    why: "There are three blocks, one per independent eigenvector. Sizes 3, 3, and 1 fit the seven dimensions.",
    hint: "Count the blocks using the eigenspace dimension, then distribute the seven dimensions among them.",
    solution: "The maximum is 2. The three blocks can have sizes 3, 3, and 1. Three size-three blocks would require nine dimensions.",
    controls: [{ key: "n", label: "Applications n", min: 0, max: 12, step: 1 }],
    draw(s, g) {
      const j = s.matrices.jordan;
      const d = diagonal(j[0][0], j[0][0]);
      const iterates = [s.v];
      for (let i = 0; i < s.n; i++) iterates.push(apply(j, iterates.at(-1)));
      const diagonalImage = apply(power(d, s.n), s.v);
      g.fit([...iterates, diagonalImage]);
      g.through([1, 0], teal);
      g.path(iterates, violet, { dots: true });
      if (s.n) {
        g.arrow(diagonalImage, teal, "Dⁿv");
        g.arrow(iterates.at(-1), violet, "Jⁿv");
      }
      g.arrow(s.v, blue, "v", "v", "Starting vector");
      return {
        readout: matrix("Diagonal map", "D", d, false, "diagonal") + matrix("Jordan block shape", "J", j, true, "jordan") +
          note("The diagonal entries share an eigenvalue. The upper-right entry controls the shear."),
        legend: [["Starting vector", blue], ["Diagonal output", teal], ["Jordan iterates", violet]],
      };
    },
  },
  {
    id: "svd", title: "Singular Value Decomposition",
    intro: "A matrix sends the unit circle to an ellipse whose semiaxis lengths are the singular values. Drag its column vectors or use the stages to see how alignment and scaling create the ellipse.",
    lab: "Shape the ellipse",
    question: "Give a nondiagonal 2 × 2 matrix that maps the unit circle to exactly the same ellipse as diag(3, 1) and reverses orientation.",
    kind: "matrix",
    answer: a => det(a) < 0 && Math.max(Math.abs(a[0][1]), Math.abs(a[1][0])) > 1e-8 &&
      matrixNear(multiply(a, transpose(a)), diagonal(9, 1), .002),
    why: "The rows give the right ellipse because AAᵀ = diag(9, 1). A negative determinant reverses orientation.",
    hint: "A reflection can rearrange points around the unit circle while leaving the whole circle in place. Try reflecting before stretching.",
    solution: "One example is A = [[0, 3], [1, 0]]. It swaps the input axes before scaling them by 3 and 1, so it traces the same ellipse and reverses orientation.",
    controls: [{ values: ["Full map", "Align input", "Scale", "Collapse"] }],
    draw(s, g) {
      const a = s.matrices.svd;
      const { v, u, sigma } = svd(a);
      const shown = [a, transpose(v), diagonal(...sigma), multiply(multiply(u, diagonal(sigma[0], 0)), transpose(v))][s.mode];
      const circle = Array.from({ length: 101 }, (_, i) => [Math.cos(i * Math.PI / 50), Math.sin(i * Math.PI / 50)]);
      const images = circle.map(p => apply(shown, p));
      g.fit(images);
      g.path(circle, "#8d9bbf", { dashed: true });
      g.path(images, violet, { fill: "#8351d525" });
      if (s.mode === 0) {
        g.arrow(vectorColumn(a, 0), blue, "Ae₁", "svd:0", "First matrix column");
        g.arrow(vectorColumn(a, 1), teal, "Ae₂", "svd:1", "Second matrix column");
      } else if (s.mode === 2) {
        g.arrow([sigma[0], 0], blue, "σ₁");
        g.arrow([0, sigma[1]], teal, "σ₂");
      }
      return {
        readout: matrix("Full transformation", "A", a, false, "svd") +
          equation("Singular values", `${fmt(sigma[0])} &nbsp;·&nbsp; ${s.mode === 3 ? "0" : fmt(sigma[1])}`) +
          note(["Drag the column tips to reshape the ellipse.", "Vᵀ aligns the input directions with the axes. The circle keeps its shape.", "Σ stretches the two coordinate directions independently.", "The second singular value is set to zero."][s.mode]),
        legend: [["Unit circle", "#8d9bbf"], ["Transformed circle", violet]], tip: s.mode ? "Switch stages to follow the SVD" : "Drag the column tips",
      };
    },
  },
  {
    id: "cayley-hamilton", title: "Determinants and Cayley–Hamilton",
    intro: "The determinant measures signed area or volume scaling. Change the columns to see that scaling, then use the determinant and trace to predict how a 2 × 2 matrix acts twice.",
    lab: "Cayley–Hamilton: compare the outputs",
    question: "A real 2 × 2 matrix satisfies A² = 3A − 2I, and A differs from both I and 2I. What is the rank of A − I?",
    answer: n => n === 1,
    why: "The equation factors as (A − I)(A − 2I) = 0. Since A − 2I is nonzero, A − I has a nontrivial kernel. Since A − I is nonzero, its rank is 1.",
    hint: "Factor the matrix polynomial. What must happen to every vector in the image of A − 2I?",
    solution: "The rank is 1. From (A − I)(A − 2I) = 0, the nonzero image of A − 2I lies in the kernel of A − I. Since A − I is itself nonzero, it has rank 1.",
    controls: [{ values: ["Compare outputs", "Show difference"] }],
    draw(s, g) {
      const a = s.matrices.polynomial;
      const squared = power(a, 2);
      const output = apply(squared, s.v);
      g.fit([s.v, output]);
      if (s.mode) g.point([0, 0], teal, "p(A)v");
      else {
        g.arrow(output, violet, "A²v", null, null, 6);
        const reduced = add(scale(a, trace(a)), scale(identity, -det(a)));
        g.arrow(apply(reduced, s.v), teal, "tr(A)Av − det(A)v", null, null, 2, 19);
      }
      g.arrow(s.v, blue, "v", "v", "Input vector");
      const signedTerm = (n, suffix = "") => ` ${n < 0 ? "−" : "+"} ${fmt(Math.abs(n))}${suffix}`;
      return {
        readout: matrix("Transformation", "A", a, false, "polynomial") +
          equation("Characteristic polynomial", "p(t) = t²" + signedTerm(-trace(a), "t") + signedTerm(det(a))) +
          (s.mode ? matrix("Difference", "p(A)", scale(identity, 0), true) : note("Cayley–Hamilton gives A² = tr(A)A − det(A)I, so the two arrows overlap for every input.")),
        legend: s.mode ? [["Input", blue], ["Difference", teal]] : [["Input", blue], ["Squared output", violet], ["Reduced output", teal]],
      };
    },
  },
  {
    id: "matrix-functions", title: "Matrix Functions",
    intro: "The path starts at x(0) = x₀. At every instant, multiply the current position x(t) by A to get its velocity x′(t) = Ax(t). These two conditions determine the whole path. Drag x₀ to change the starting point, or choose a preset to change the velocity rule.",
    lab: "Follow the path over time",
    description: "The solution is x(t) = e<sup>tA</sup>x₀, where the matrix exponential is e<sup>tA</sup> = I + tA + (t²/2!)A² + ⋯. The blue arrow marks x₀, the purple arrow marks x(t), and the purple curve traces the tip between time 0 and the selected time. The faint grid shows where the same map sends other starting points.",
    question: "Give a nonzero real 2 × 2 generator A such that eᴬ = I. You can enter multiples of π, for example 2pi.",
    kind: "matrix", calculator: true,
    answer: a => {
      const turns = Math.sqrt(det(a)) / (2 * Math.PI);
      return near(trace(a), 0) && turns > .5 && near(turns, Math.round(turns), .001);
    },
    why: "The eigenvalues are a nonzero imaginary pair with angular frequency a whole multiple of 2π, so the flow returns to identity at time 1.",
    hint: "The rotation preset eventually brings every point back. Can you speed up its generator so one full turn takes one unit of time?",
    solution: "One example is A = [[0, −2π], [2π, 0]]. It generates a rotation through 2π radians in one unit of time, so eᴬ = I.",
    controls: [{ values: ["Rotation", "Shear", "Contraction", "Custom"] }, { key: "t", label: "Time t", min: 0, max: 6.3, step: .05 }],
    draw(s, g) {
      const a = selectedMatrix(s, "generator", flowPresets);
      const flow = t => exponential(a, t);
      const current = flow(s.t);
      const points = Array.from({ length: 64 }, (_, i) => apply(flow(i * s.t / 63), s.v));
      g.fit(points);
      g.lattice(current);
      g.path(points, violet);
      g.arrow(points.at(-1), violet, "x(t)");
      g.arrow(s.v, blue, "x₀", "v", "Starting vector");
      return {
        readout: matrix("Generator", "A", a, false, "generator") + matrix("Evolution at time t", "eᵗᴬ", current, true) +
          (s.mode < flowPresets.length ? note([
            "The velocity is perpendicular to the position, so the tip travels around a circle.",
            "The vertical coordinate stays fixed and determines the horizontal velocity.",
            "Both coordinates decay toward zero. The horizontal coordinate decays faster.",
          ][s.mode]) : ""),
        legend: [["Starting vector", blue], ["Position and path", violet]],
        tip: "Drag x₀ or move the time slider",
      };
    },
  },
  ...customLessons.map(lesson => lesson.section),
];

const diagramNames = ["standard", "standard-image", "new-input", "new-image"];
const square = [[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]];
const singleWidth = 720;
const singleHeight = 342;
const smallWidth = 360;
const smallHeight = 248;
const arrowColors = [blue, violet, teal];

function drawDiagram(s) {
  const { a, vBasis: v, uBasis: u } = s.matrices;
  const image = multiply(u, a);
  const canChangeOutput = invertible(u);
  const canChangeInput = invertible(v);
  const b = canChangeInput ? multiply(image, inverse(v)) : null;
  const sharedUnit = activePointer?.panel === "change-of-basis" ? activePointer.unit :
    fitUnit([identity, a, v, image].flatMap(transpose), smallWidth, smallHeight);
  const graphs = diagramNames.map((_, i) => graph({
    width: smallWidth,
    height: smallHeight,
    unit: i === 0 ? 46 : sharedUnit,
    axes: i < 2 || s.showStandardLattice,
    gridLines: i < 2,
  }));
  graphs[2].lattice(v);
  graphs[3].lattice(v);
  [identity, a, v, image].forEach((m, i) => {
    const prefix = ["e", "Ae", "Ve", b ? "BVe" : "UAe"][i];
    const key = [null, "a", "vBasis", canChangeOutput ? "mapped" : null][i];
    for (const j of [0, 1]) {
      graphs[i].arrow(vectorColumn(m, j), arrowColors[j], prefix + subscript(j + 1),
        key && key + ":" + j, prefix + " column " + (j + 1));
    }
  });
  const noteText = !canChangeInput ? "V is singular. Move its columns apart to define the bottom map B." :
    !canChangeOutput ? "U is singular. Change its entries to recover U⁻¹ and drag the bottom-right image." :
    "Drag the bottom-right tips to change the image in the new coordinates. U converts the standard output into those coordinates.";
  return {
    graphs,
    readout: equation("Two routes, same result", "A = U⁻¹BV") +
      matrix("Standard map", "A", a, false, "a") + matrix("Input coordinates", "V", v, false, "vBasis") +
      matrix("Output coordinates", "U", u, false, "uBasis") + matrix("Map in new coordinates", "B", b, true, canChangeOutput ? "b" : null) +
      note(noteText, !canChangeInput || !canChangeOutput),
    legend: [["First column", blue], ["Second column", violet]],
    tip: "Drag the colored tips or edit the matrix entries",
  };
}


const eigenCases = [[[1.5, .65], [0, .55]], [[1, .75], [0, 1]]];
const caseTabs = ["Example 1", "Example 2"];

function hasDiagonalBasis(a, v) {
  if (!invertible(v)) return false;
  const d = endBasis(a, v);
  const [first, second] = transpose(v).map(column => Math.hypot(...column));
  return Math.max(Math.abs(d[0][1]) * first / second, Math.abs(d[1][0]) * second / first) <= .025;
}

const eigenExercise = {
  id: "eigen-exercise", lab: "Try to diagonalize each example",
  diagram: "similarity",
  controls: [{ key: "example", values: caseTabs }],
  draw(s) {
    const index = s.example;
    const a = eigenCases[index];
    const key = "case" + index;
    const v = s.matrices[key];
    const image = multiply(a, v);
    const b = endBasis(a, v);
    const unit = activePointer?.panel === "eigen-exercise" ? activePointer.unit :
      fitUnit([identity, a, v, image].flatMap(transpose), smallWidth, smallHeight);
    const graphs = diagramNames.map((_, i) => graph({ width: smallWidth, height: smallHeight, unit: i === 0 ? 46 : unit, gridLines: i < 2 }));
    graphs[2].lattice(v);
    graphs[3].lattice(v);
    [identity, a, v, image].forEach((m, i) => {
      const prefix = ["e", "Ae", "Ve", "AVe"][i];
      for (const j of [0, 1]) {
        graphs[i].arrow(vectorColumn(m, j), arrowColors[j], prefix + subscript(j + 1),
          i === 2 ? key + ":" + j : null, prefix + " column " + (j + 1));
      }
    });
    return {
      graphs,
      readout: matrix("Standard map", "A", a) + matrix("Your basis", "V", v, false, key) +
        matrix("Map in your basis", "V⁻¹AV", b, true) +
        note(!b ? "Choose two independent columns for V." :
          index === 0 && hasDiagonalBasis(a, v) ? "This basis makes the matrix diagonal within drag precision." :
          "Try choosing columns so each image stays on its own basis line.", !b),
      legend: [["First column", blue], ["Second column", violet]], tip: "Drag the basis tips in the bottom-left plane",
    };
  },
};


const orthogonalPanel = {
  id: "orthogonal-example", lab: "Orthogonal change of basis in 2D",
  description: "Rotate or uniformly scale the basis V = sQ. Its axes stay perpendicular, and the common scale cancels in V⁻¹AV.",
  controls: [
    { key: "angle", label: "Axis angle", min: 0, max: 180, step: 1, suffix: "°" },
    { key: "basisScale", label: "Basis scale", min: .5, max: 2.5, step: .05, suffix: "×" },
  ],
  draw(s, g) {
    const q = rotation(s.angle * radians);
    const v = scale(q, s.basisScale);
    const a = s.matrices.orthogonal;
    const transformed = inOrthogonalBasis(a, q);
    g.lattice(v);
    for (let i = 0; i < 2; i++) g.arrow(vectorColumn(v, i), arrowColors[i], "v" + subscript(i + 1));
    return {
      readout: matrix("Standard matrix", "A", a, false, "orthogonal") +
        matrix("Scaled basis", "V", v) + matrix("Matrix in the new basis", "V⁻¹AV", transformed, true, "rotated"),
      legend: [["First basis vector", blue], ["Second basis vector", violet]], tip: "Adjust the angle or scale",
    };
  },
};

const orthogonal3DPanel = {
  id: "orthogonal-3d", lab: "Orthogonal change of basis in 3D", projected: true,
  description: "Rotate the basis about the x-, y-, and z-axes. The three basis vectors stay perpendicular and have length 1, so Q⁻¹ = Qᵀ.",
  controls: [
    { key: "basisX", label: "Rotation about x", min: -180, max: 180, step: 1, suffix: "°" },
    { key: "basisY", label: "Rotation about y", min: -180, max: 180, step: 1, suffix: "°" },
    { key: "basisZ", label: "Rotation about z", min: -180, max: 180, step: 1, suffix: "°" },
  ],
  draw(s, g) {
    const q = basisRotation3D(s);
    const a = s.matrices.orthogonal3D;
    const { project } = orthographicView(32 * radians);
    const standard = [[1.45, 0, 0], [0, 1.45, 0], [0, 0, 1.45]].map(project);
    g.fit(standard, 96);
    for (const n of [-1.5, -1, -.5, 0, .5, 1, 1.5]) {
      g.path([project([n, -1.5, 0]), project([n, 1.5, 0])], "#e2e7f5");
      g.path([project([-1.5, n, 0]), project([1.5, n, 0])], "#e2e7f5");
    }
    standard.forEach((tip, i) => g.arrow(tip, "#75819f", ["x", "y", "z"][i], null, null, 1.2));
    transpose(q).forEach((column, i) => g.arrow(project(column), arrowColors[i], "q" + subscript(i + 1)));
    return {
      readout: matrix("Standard matrix", "A", a, false, "orthogonal3D") +
        matrix("Matrix in the new basis", "QᵀAQ", inOrthogonalBasis(a, q), true, "rotated3D"),
      legend: [["Standard axes", "#75819f"], ["q₁", blue], ["q₂", violet], ["q₃", teal]], tip: "Rotate the colored basis",
    };
  },
};

function basisRotation3D(s) {
  const [[cx, sx], [cy, sy], [cz, sz]] = [s.basisX, s.basisY, s.basisZ].map(degrees =>
    [Math.cos(degrees * radians), Math.sin(degrees * radians)]);
  const x = [[1, 0, 0], [0, cx, -sx], [0, sx, cx]];
  const y = [[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]];
  const z = [[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]];
  return multiply(z, multiply(y, x));
}

function orthographicView(azimuth) {
  const elevation = Math.PI / 6;
  const horizontal = [Math.cos(azimuth), Math.sin(azimuth)];
  const alongView = (x, y) => x * horizontal[0] + y * horizontal[1];
  return {
    depth: ([x, y, z]) => alongView(x, y) * Math.cos(elevation) + z * Math.sin(elevation),
    project: ([x, y, z]) => [-x * horizontal[1] + y * horizontal[0],
      -alongView(x, y) * Math.sin(elevation) + z * Math.cos(elevation)],
  };
}

const areaPanel = {
  id: "area", lab: "Determinant in 2D",
  description: "The unit square has area 1. The image’s area is |det A|, and the sign records whether the column order flips orientation.",
  draw(s) {
    const a = s.matrices.area;
    const image = square.map(point => apply(a, point));
    const unit = activePointer?.panel === "area" ? activePointer.unit : fitUnit(image, smallWidth, smallHeight);
    const original = graph({ width: smallWidth, height: smallHeight, unit: 46 });
    const mapped = graph({ width: smallWidth, height: smallHeight, unit, gridLines: false });
    original.path(square, blue, { fill: "#4149d824" });
    original.arrow([1, 0], blue, "e₁");
    original.arrow([0, 1], violet, "e₂");
    mapped.lattice(a);
    mapped.path(image, teal, { fill: "#087f7530" });
    mapped.arrow(vectorColumn(a, 0), blue, "Ae₁", "area:0", "First matrix column");
    mapped.arrow(vectorColumn(a, 1), violet, "Ae₂", "area:1", "Second matrix column");
    const signed = det(a);
    return {
      graphs: [original, mapped],
      readout: matrix("Transformation", "A", a, false, "area") +
        equation("Signed area", "det A = " + fmt(signed)) + note(
          near(signed, 0, 1e-12) ? "The image has collapsed to zero area." :
          signed < 0 ? "The image reverses orientation." : "The image preserves orientation."),
      legend: [["Unit square", blue], ["Image cell", teal]], tip: "Drag the image columns",
    };
  },
};

const volumePanel = {
  id: "volume", lab: "Determinant in 3D", projected: true,
  description: "The three columns span a parallelepiped. Its volume is |det A|. Rotate the view or edit the columns to see the solid change.",
  controls: [{ key: "azimuth", label: "View angle", min: 0, max: 360, step: 1, suffix: "°" }],
  draw(s, g) {
    const a = s.matrices.volume;
    const { depth, project } = orthographicView(s.azimuth * radians);
    const vertices = Array.from({ length: 8 }, (_, i) => a.map(row =>
      row.reduce((sum, entry, j) => sum + ((i >> j) & 1) * entry, 0)));
    const points = vertices.map(project);
    const anchor = points[7].map(n => n / 2);
    g.center(anchor);
    g.fit(points, 92);
    const faces = [[0, 1, 3, 2], [4, 5, 7, 6], [0, 1, 5, 4], [2, 3, 7, 6], [0, 2, 6, 4], [1, 3, 7, 5]];
    const faceColors = ["#4149d822", "#4149d846", "#8351d527", "#8351d54a", "#087f7526", "#087f7549"];
    faces.map((indices, i) => ({
      indices, fill: faceColors[i], depth: indices.reduce((sum, index) => sum + depth(vertices[index]), 0),
    })).sort((left, right) => left.depth - right.depth).forEach(({ indices, fill }) =>
      g.path([...indices, indices[0]].map(i => points[i]), "#818cbb", { fill }));
    for (let i = 0; i < 3; i++) g.arrow(points[1 << i], arrowColors[i], "Ae" + subscript(i + 1));
    const signed = det3(a);
    return {
      readout: matrix("Transformation", "A", a, false, "volume") +
        equation("Signed volume", "det A = " + fmt(signed)) + note("Volume = " + fmt(Math.abs(signed))),
      legend: [["Ae₁", blue], ["Ae₂", violet], ["Ae₃", teal]], tip: "Use the view angle slider",
    };
  },
};

function fitUnit(points, width, height, maxUnit = 46, center = [0, 0]) {
  const extents = [0, 1].map(i => Math.max(.001, ...points.map(p => Math.abs(p[i] - center[i]))));
  return Math.min(maxUnit, (width / 2 - 47) / extents[0], (height / 2 - 30) / extents[1]);
}

function inputNumber(text) {
  const str = text.trim().toLowerCase().replaceAll("−", "-").replaceAll("π", "pi").replace(/\s/g, "");
  if (!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)?(?:e[+-]?\d+)?(?:\*?pi)?(?:\/[+-]?(?:\d+(?:\.\d*)?|\.\d+))?$/.test(str)) return NaN;
  const [numerator, denominator = "1"] = str.split("/");
  const raw = numerator.replace(/\*?pi$/, "");
  const value = numerator.includes("pi") ? (raw === "-" ? -1 : Number(raw === "+" || raw === "" ? "1" : raw)) * Math.PI : Number(raw);
  return /\d|pi/.test(numerator) ? value / Number(denominator) : NaN;
}

function subscript(n) {
  return String(n).replace(/\d/g, digit => "₀₁₂₃₄₅₆₇₈₉"[Number(digit)]);
}


const editorPresets = { eigen: eigenPresets, step: powerPresets, generator: flowPresets };

function setMatrix(key, value) {
  state.matrices[key] = value;
  if (state.linkBases && (key === "uBasis" || key === "vBasis")) {
    state.matrices.uBasis = value;
    state.matrices.vBasis = value;
  }
}

function editEntry(key, i, j, value) {
  const m = state.matrices;
  const replace = a => a.map((row, r) => row.map((n, c) => r === i && c === j ? value : n));
  if (key === "rotated" || key === "rotated3D") {
    const source = key === "rotated" ? "orthogonal" : "orthogonal3D";
    const q = key === "rotated" ? rotation(state.angle * radians) : basisRotation3D(state);
    const rotated = inOrthogonalBasis(m[source], q);
    m[source] = inOrthogonalBasis(replace(rotated), transpose(q));
  } else if (key === "b") {
    const b = multiply(multiply(m.uBasis, m.a), inverse(m.vBasis));
    m.a = multiply(multiply(inverse(m.uBasis), replace(b)), m.vBasis);
  } else if (key === "diagonal" || (key === "jordan" && i === j)) {
    m.jordan = [[value, m.jordan[0][1]], [0, value]];
  } else if (editorPresets[key]) {
    const presets = editorPresets[key];
    m[key] = replace(selectedMatrix(state, key, presets));
    state.mode = presets.length;
    state.customized = true;
  } else {
    setMatrix(key, replace(m[key]));
  }
}

function matrix(label, symbol, values, accent = false, editor) {
  const body = values ? values.flatMap((row, i) => row.map((value, j) => {
    const fixed = (editor === "diagonal" && i !== j) || (editor === "jordan" && i === 1 && j === 0);
    if (!editor || fixed) return `<span>${fmt(value)}</span>`;
    const shown = value === 0 || Math.abs(value) < 1e-13 ? 0 : Number(value.toPrecision(5));
    return `<input type="text" inputmode="text" data-matrix="${editor}" data-row="${i}" data-column="${j}"
      aria-label="${symbol}, row ${i + 1}, column ${j + 1}" value="${shown}" autocomplete="off" spellcheck="false">`;
  })).join("") : "";
  const description = editor ? `role="group" aria-label="${label}, editable entries"` :
    `role="img" aria-label="Rows: ${values?.map(row => row.map(fmt).join(", ")).join("; ")}"`;
  return `<div class="matrix-card${accent ? " accent" : ""}"><div class="matrix-label"><span>${label}</span><strong>${symbol}</strong></div>
    ${values ? `<div class="matrix${editor ? " editable" : ""}" style="--matrix-size:${values.length}" ${description}>${body}</div>` :
    '<p class="inspector-note">Undefined for this basis.</p>'}</div>`;
}

const equation = (label, content) => `<div class="matrix-card accent"><div class="matrix-label">${label}</div><div class="equation">${content}</div></div>`;
const note = (content, warning = false) => `<p class="inspector-note${warning ? " warning" : ""}">${content}</p>`;


function graph({ width = singleWidth, height = singleHeight, unit: lockedUnit, axes = true, gridLines = true, gridDivisions = 3.5, axisLabels, tickOffsets } = {}) {
  const parts = [];
  let unit = lockedUnit ?? 46;
  let viewCenter = [0, 0];
  const pixel = ([x, y]) => [width / 2 + (x - viewCenter[0]) * unit, height / 2 - (y - viewCenter[1]) * unit];
  const line = (p, q, attributes) => {
    const [x1, y1] = pixel(p);
    const [x2, y2] = pixel(q);
    return `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" ${attributes}/>`;
  };
  const label = (p, text, attributes, horizontal = 0, vertical = 0) => {
    const [x, y] = pixel(p);
    return `<text x="${x + horizontal}" y="${y + vertical}" ${attributes}>${text}</text>`;
  };
  const circle = (p, r, attributes) => {
    const [x, y] = pixel(p);
    return `<circle cx="${x}" cy="${y}" r="${r}" ${attributes}/>`;
  };


  function grid() {
    if (!axes) return [];
    const items = [];
    const xExtent = width / (2 * unit);
    const yExtent = height / (2 * unit);
    const rawStep = yExtent / gridDivisions;
    const base = 10 ** Math.floor(Math.log10(rawStep));
    const step = rawStep <= 1 ? 1 : [1, 2, 5, 10].find(n => n * base >= rawStep) * base;
    for (let i = -Math.floor(xExtent / step); i <= Math.floor(xExtent / step); i++) {
      if (!i) continue;
      const x = i * step;
      if (gridLines) items.push(line([x, -yExtent], [x, yExtent], 'class="grid-line"'));
      if (Math.abs(x) < xExtent * .92) items.push(label([x, 0], fmt(x + (tickOffsets?.[0] ?? 0)), 'class="tick-label" text-anchor="middle"', 0, 14));
    }
    for (let i = -Math.floor(yExtent / step); i <= Math.floor(yExtent / step); i++) {
      if (!i) continue;
      const y = i * step;
      if (gridLines) items.push(line([-xExtent, y], [xExtent, y], 'class="grid-line"'));
      if (Math.abs(y) < yExtent * .95) items.push(label([0, y], fmt(y + (tickOffsets?.[1] ?? 0)), 'class="tick-label" text-anchor="end"', -7, 3));
    }
    items.push(line([-xExtent, 0], [xExtent, 0], 'class="axis"'));
    items.push(line([0, -yExtent], [0, yExtent], 'class="axis"'));
    if (!tickOffsets) items.push(label([0, 0], "0", 'class="tick-label" text-anchor="end"', -7, 14));
    items.push(axisLabels ? label([xExtent, 0], axisLabels[0], 'class="axis-label" text-anchor="end"', -8, -8) :
      label([xExtent, 0], "x", 'class="axis-label"', -15, -8));
    items.push(label([0, yExtent], axisLabels?.[1] ?? "y", 'class="axis-label"', 8, 15));
    return items;
  }

  return {

    get unit() { return unit; },
    fit(points, maxUnit) {
      if (lockedUnit == null) unit = fitUnit(points, width, height, maxUnit, viewCenter);
    },
    center(point) { viewCenter = point; },
    glow(p) {
      const factor = Math.hypot(width, height) / (unit * Math.hypot(...p));
      const ends = [p.map(n => -n * factor), p.map(n => n * factor)];
      parts.push(line(...ends, 'class="eigen-halo"'));
      parts.push(line(...ends, 'class="eigenline"'));
    },
    highlightVector(p) {
      parts.push(line([0, 0], p, 'class="eigen-halo"'));
      parts.push(circle(p, 15, 'class="vector-tip-halo"'));
    },
    arrow(p, color, text, key, name, weight = 3, labelOffset = -12) {
      const [x, y] = pixel(p);
      const [ox, oy] = pixel([0, 0]);
      const angle = Math.atan2(y - oy, x - ox) * 180 / Math.PI;
      if (Math.hypot(x - ox, y - oy) > 6) {
        const dash = weight === 1.5 ? 'stroke-dasharray="4 4"' : "";
        parts.push(line([0, 0], p, `stroke="${color}" stroke-width="${weight}" ${dash} stroke-linecap="round"`));
        parts.push(`<path d="M -10,-4.5 L 0,0 L -10,4.5 Z" transform="translate(${x} ${y}) rotate(${angle})" fill="${color}"/>`);
      }
      if (text) parts.push(label(p, text, `class="vector-label" fill="${color}"`, 10, labelOffset));
      if (key) {
        parts.push(circle(p, 10, `fill="${color}" opacity=".16"`));
        parts.push(circle(p, 5, `fill="${color}" stroke="white" stroke-width="1.5"`));
        parts.push(circle(p, 15, `class="handle" data-handle="${key}" fill="transparent" tabindex="0" role="button" aria-label="${name} at (${fmt(p[0])}, ${fmt(p[1])}). Use arrow keys to move it."`));
      }
    },
    through(p, color) {
      const factor = Math.hypot(width, height) / (unit * Math.max(.01, Math.hypot(...p)));
      parts.push(line(p.map(x => -factor * x), p.map(x => factor * x), `stroke="${color}" opacity=".55" stroke-width="1.5" stroke-dasharray="5 5"`));
    },
    lattice(matrix, coverView = false) {
      const reach = Math.max(16, Math.hypot(width, height) / (unit * Math.max(.01, ...matrix.flat().map(Math.abs))));
      const style = i => `stroke="${i === 0 ? "#818aea" : "#b5bdf1"}" stroke-width="${i === 0 ? 1.25 : 1}" opacity="${i === 0 ? .52 : .48}"`;
      if (coverView && invertible(matrix)) {
        const inverseMatrix = inverse(matrix);
        const corners = [-1, 1].flatMap(x => [-1, 1].map(y =>
          apply(inverseMatrix, [viewCenter[0] + x * width / (2 * unit), viewCenter[1] + y * height / (2 * unit)])));
        const [xLimit, yLimit] = transpose(corners).map(entries => Math.ceil(Math.max(...entries.map(Math.abs))));
        const xStep = Math.max(1, Math.ceil(xLimit / 40));
        const yStep = Math.max(1, Math.ceil(yLimit / 40));
        for (let x = -Math.floor(xLimit / xStep) * xStep; x <= xLimit; x += xStep) {
          parts.push(line(apply(matrix, [x, -yLimit]), apply(matrix, [x, yLimit]), style(x)));
        }
        for (let y = -Math.floor(yLimit / yStep) * yStep; y <= yLimit; y += yStep) {
          parts.push(line(apply(matrix, [-xLimit, y]), apply(matrix, [xLimit, y]), style(y)));
        }
        return;
      }
      for (let i = -16; i <= 16; i++) {
        parts.push(line(apply(matrix, [i, -reach]), apply(matrix, [i, reach]), style(i)));
        parts.push(line(apply(matrix, [-reach, i]), apply(matrix, [reach, i]), style(i)));
      }
    },
    path(points, color, { dashed = false, dots = false, fill = "none" } = {}) {
      parts.push(`<polyline points="${points.map(p => pixel(p).join(",")).join(" ")}" fill="${fill}" stroke="${color}" stroke-width="2" stroke-linejoin="round" ${dashed ? 'stroke-dasharray="5 5"' : ""}/>`);
      if (dots) points.forEach(p => parts.push(circle(p, 3, `fill="${color}"`)));
    },
    point(p, color, text, radius = 5) {
      parts.push(circle(p, radius, `fill="${color}"`));
      if (text) parts.push(label(p, text, `class="vector-label" fill="${color}"`, 9, -10));
    },
    render() {
      return [...grid(), ...parts].join("");
    },
  };
}

const storageKey = "linear-lab-completed-v2";
let completed = new Set();
try {
  const saved = JSON.parse(localStorage.getItem(storageKey) || "[]");
  if (Array.isArray(saved)) completed = new Set(saved.filter(id => sections.some(section => section.id === id)));
} catch {
  // The app remains usable when browser storage is unavailable.
}

const main = document.querySelector("#lesson");
const menu = document.querySelector("#menu-button");
const sidebar = document.querySelector("#sidebar");
const states = new Map();
let section;
let state;
let activePointer = null;

function setMenu(open) {
  sidebar.classList.toggle("open", open);
  menu.setAttribute("aria-expanded", String(open));
}

menu.innerHTML = icon("menu");
menu.addEventListener("click", () => setMenu(!sidebar.classList.contains("open")));
document.addEventListener("keydown", event => {
  if (event.key === "Escape" && sidebar.classList.contains("open")) {
    setMenu(false);
    menu.focus();
  }
});

function updateNavigation() {
  document.querySelector("#sections").innerHTML = sections.map((item, i) => `
    <a class="nav-item" href="#${item.id}" ${item === section ? 'aria-current="page"' : ""}>
      <span class="nav-index">${String(i + 1).padStart(2, "0")}</span>
      <span>${item.title}</span>
      ${completed.has(item.id) ? `<span class="nav-done" aria-label="Challenge completed">${icon("check", "nav-done")}</span>` : ""}
    </a>`).join("");
  document.querySelector("#progress-count").textContent = `${completed.size} / ${sections.length}`;
  const track = document.querySelector("#progress-track");
  track.setAttribute("aria-valuenow", completed.size);
  track.setAttribute("aria-valuemax", sections.length);
  track.firstElementChild.style.width = `${100 * completed.size / sections.length}%`;
}


let activePanels = [];

function inspectorControls(panel) {
  return (panel.controls || []).map(control => {
    const key = control.key || "mode";
    if (control.values) return `<div class="segmented" role="group" aria-label="${key === "example" ? "Challenge example" : "Plot view"}">${control.values.map((value, i) =>
      `<button type="button" data-mode="${i}" data-key="${key}" aria-pressed="${i === state[key]}">${value}</button>`).join("")}</div>`;
    return `<label class="control"><span>${control.label}<output for="slider-${key}">${fmt(state[key])}${control.suffix || ""}</output></span>
      <input type="range" id="slider-${key}" data-control="${key}" data-suffix="${control.suffix || ""}"
        min="${control.min}" max="${control.max}" step="${control.step}" value="${state[key]}"></label>`;
  }).join("");
}

function plotMarkup(panel, name, title, small = false) {
  const width = small ? smallWidth : singleWidth;
  const height = small ? smallHeight : singleHeight;
  const id = `clip-${panel.id}-${name}`;
  return `<div class="plot-cell" data-cell="${name}">
    ${small ? `<h3>${title}</h3>` : ""}
    <svg class="plot${small ? " small-plot" : ""}" viewBox="0 0 ${width} ${height}" role="group" aria-label="${title}">
      <defs><clipPath id="${id}"><rect width="${width}" height="${height}"/></clipPath></defs>
      <g class="plot-content" clip-path="url(#${id})"></g>
    </svg></div>`;
}

const horizontalDiagramArrow = '<svg viewBox="0 0 54 16" aria-hidden="true"><path d="M2 8h49m-7-6 7 6-7 6"/></svg>';
const verticalDiagramArrow = '<svg viewBox="0 0 16 46" aria-hidden="true"><path d="M8 2v41m-6-7 6 7 6-7"/></svg>';

function panelPlots(panel) {
  if (panel.diagram) {
    const general = panel.diagram === "general";
    const diagramLabels = ["Standard input", "Standard output", general ? "Input in new coordinates" : "Your basis V",
      general ? "Output on the V lattice" : "Images on the V lattice"];
    const horizontalArrow = general ? horizontalDiagramArrow : '<span aria-hidden="true">→</span>';
    const verticalArrow = general ? verticalDiagramArrow : '<span aria-hidden="true">↑</span>';
    return `<div class="diagram${general ? " diagram-general" : ""}">${diagramNames.map((name, i) => plotMarkup(panel, name, diagramLabels[i], true)).join("")}
      <span class="diagram-arrow horizontal top" aria-label="A takes standard input to standard output"><b>A</b>${horizontalArrow}</span>
      <span class="diagram-arrow horizontal bottom" aria-label="B takes input in the new coordinates to output in the new coordinates"><b>B</b>${horizontalArrow}</span>
      <span class="diagram-arrow vertical left" aria-label="${general ? "V changes input coordinates" : "V takes basis coordinates to standard input"}"><b>V</b>${verticalArrow}</span>
      <span class="diagram-arrow vertical right" aria-label="${general ? "U changes output coordinates" : "V takes basis coordinates to standard output"}"><b>${general ? "U" : "V"}</b>${verticalArrow}</span>
    </div>`;
  }
  if (panel.id === "area") return `<div class="paired-plots">${plotMarkup(panel, "domain", "Standard lattice", true)}
    ${plotMarkup(panel, "image", "Image lattice", true)}</div>`;
  return plotMarkup(panel, "main", panel.id === "volume" ? "Projected parallelepiped in three dimensions" : panel.lab);
}

function panelMarkup(panel, reset = false) {
  return `<section class="card lab" data-panel="${panel.id}" aria-labelledby="lab-${panel.id}">
    <div class="lab-header">
      <div class="heading-group"><span class="heading-icon">${icon("grid")}</span><h2 id="lab-${panel.id}">${panel.lab}</h2></div>
      ${reset ? `<button type="button" id="reset" class="icon-button" aria-label="Reset the section’s plots">${icon("reset")} Reset</button>` : ""}
    </div>
    ${panel.description ? `<p class="panel-description">${panel.description}</p>` : ""}
    ${panel.id === "eigen-exercise" ? `<div class="exercise-tabs controls">${inspectorControls(panel)}</div>` : ""}
    <div class="lab-content">
      <div class="plot-side">
        ${panelPlots(panel)}
        ${panel.diagram === "general" ? `<div class="diagram-controls">
          <label class="diagram-toggle"><input type="checkbox" data-control="linkBases"
            ${state.linkBases ? "checked" : ""}> Keep U = V</label>
          <label class="diagram-toggle"><input type="checkbox" data-control="showStandardLattice"
            ${state.showStandardLattice ? "checked" : ""}> Show standard lattice</label>
        </div>` : ""}
        <div class="plot-caption"><div class="legend"></div><div class="plot-tip"></div></div>
      </div>
      <div class="inspector">
        <div class="readout"></div>
        <p class="editor-feedback" role="status" hidden></p>
        ${panel.id === "eigen-exercise" ? "" : `<div class="controls">${inspectorControls(panel)}</div>`}
      </div>
    </div>
  </section>`;
}

function paint(focusHandle, focusPlot) {
  const editor = document.activeElement.closest("[data-matrix]");
  const draft = editor && { value: editor.value, start: editor.selectionStart, end: editor.selectionEnd,
    key: editor.dataset.matrix, row: editor.dataset.row, column: editor.dataset.column };
  for (const panel of activePanels) {
    const root = main.querySelector(`[data-panel="${panel.id}"]`);
    const locked = activePointer?.panel === panel.id ? activePointer.unit : undefined;
    const g = graph({ unit: locked, axes: !panel.projected });
    const result = panel.draw(state, g);
    const graphs = result.graphs || [g];
    root.querySelectorAll(".plot").forEach((plot, i) => {
      plot.plotUnit = graphs[i].unit;
      plot.querySelector(".plot-content").innerHTML = graphs[i].render();
    });
    root.querySelector(".readout").innerHTML = result.readout;
    root.querySelector(".legend").innerHTML = result.legend.map(([name, color]) => `<span><i style="--swatch:${color}"></i>${name}</span>`).join("");
    root.querySelector(".plot-tip").innerHTML = `${icon("cursor")}${result.tip || "Drag the vector tip"}`;
    for (const button of root.querySelectorAll("[data-mode]")) {
      button.setAttribute("aria-pressed", String(Number(button.dataset.mode) === state[button.dataset.key]));
    }
  }
  if (draft) {
    const next = main.querySelector(`[data-matrix="${draft.key}"][data-row="${draft.row}"][data-column="${draft.column}"]`);
    if (next) {
      next.value = draft.value;
      next.setAttribute("aria-invalid", String(!validEntry(draft.key, inputNumber(draft.value))));
      next.focus({ preventScroll: true });
      next.setSelectionRange(draft.start, draft.end);
    }
  }
  if (focusHandle) focusPlot.querySelector(`[data-handle="${focusHandle}"]`)?.focus({ preventScroll: true });
}

function handleVector(key) {
  const [which, column] = key.split(":");
  if (column === undefined) return state[which];
  const m = state.matrices;
  return vectorColumn(which === "mapped" ? multiply(m.uBasis, m.a) : m[which], Number(column));
}

function moveHandle(key, point, plot) {
  const [which, column] = key.split(":");
  const m = state.matrices;
  const unit = plot.plotUnit;
  const { width, height } = plot.viewBox.baseVal;
  const bounds = [(width / 2 - 15) / unit, (height / 2 - 15) / unit].map(n => Math.min(column === undefined ? 12 : 1000, n));
  const limited = point.map((n, i) => Number(Math.max(-bounds[i], Math.min(bounds[i], n)).toPrecision(10)));
  if (column === undefined) state[which] = limited;
  else if (which === "mapped") m.a = withColumn(m.a, Number(column), apply(inverse(m.uBasis), limited));
  else setMatrix(which, withColumn(m[which], Number(column), limited));
  paint(key, plot);
}

function bindPlots() {
  for (const plot of main.querySelectorAll(".plot")) {
    plot.addEventListener("pointerdown", event => {
      const handle = event.target.closest("[data-handle]");
      if (!handle || activePointer || event.button !== 0) return;
      activePointer = { id: event.pointerId, key: handle.dataset.handle, unit: plot.plotUnit,
        panel: plot.closest("[data-panel]").dataset.panel };
      handle.focus({ preventScroll: true });
      plot.setPointerCapture(event.pointerId);
    });
    plot.addEventListener("pointermove", event => {
      if (activePointer?.id !== event.pointerId) return;
      const inverseScreen = plot.getScreenCTM()?.inverse();
      if (!inverseScreen) return;
      const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(inverseScreen);
      const { width, height } = plot.viewBox.baseVal;
      moveHandle(activePointer.key, [(point.x - width / 2) / plot.plotUnit, (height / 2 - point.y) / plot.plotUnit], plot);
    });
    for (const type of ["pointerup", "pointercancel", "lostpointercapture"]) {
      plot.addEventListener(type, event => {
        if (activePointer?.id !== event.pointerId) return;
        const { key } = activePointer;
        activePointer = null;
        paint(key, plot);
      });
    }
    plot.addEventListener("keydown", event => {
      const key = event.target.dataset.handle;
      const direction = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[event.key];
      if (!key || !direction) return;
      event.preventDefault();
      const step = event.shiftKey ? .5 : .05;
      moveHandle(key, handleVector(key).map((value, i) => value + step * direction[i]), plot);
    });
  }
}

function validEntry(key, value) {
  return Number.isFinite(value) && Math.abs(value) <= (key === "generator" ? 50 : 1000);
}

function bindControls() {
  main.onclick = event => {
    const target = event.target.closest("[data-mode]");
    if (!target) return;
    const next = Number(target.dataset.mode);
    const key = target.dataset.key;
    const editorKey = { eigenvectors: "eigen", "matrix-powers": "step", "matrix-functions": "generator" }[section.id];
    const presets = editorPresets[editorKey];
    if (key === "mode" && presets && next === presets.length && !state.customized && presets[state.mode]) {
      state.matrices[editorKey] = presets[state.mode];
    }
    state[key] = next;
    paint();
  };

  main.oninput = event => {
    const target = event.target;
    const range = target.dataset.control;
    const editor = target.dataset.matrix;
    if (range && target.type === "checkbox") {
      state[range] = target.checked;
      if (range === "linkBases" && target.checked) setMatrix("vBasis", state.matrices.vBasis);
      paint();
    } else if (range) {
      state[range] = Number(target.value);
      target.previousElementSibling.querySelector("output").textContent = fmt(state[range]) + target.dataset.suffix;
      paint();
    } else if (editor) {
      const value = inputNumber(target.value);
      const valid = validEntry(editor, value);
      target.setAttribute("aria-invalid", String(!valid));
      const feedback = target.closest("[data-panel]").querySelector(".editor-feedback");
      feedback.hidden = valid || target.value.trim() === "";
      feedback.textContent = valid ? "" :
        `Use a number between −${editor === "generator" ? 50 : 1000} and ${editor === "generator" ? 50 : 1000}.`;
      if (valid) {
        editEntry(editor, Number(target.dataset.row), Number(target.dataset.column), value);
        paint();
      }
    }
  };

  main.querySelector("#reset").addEventListener("click", () => {
    delete state.customized;
    Object.assign(state, defaults());
    for (const checkbox of main.querySelectorAll('input[type="checkbox"][data-control]')) {
      checkbox.checked = state[checkbox.dataset.control];
    }
    for (const panel of activePanels) {
      const root = main.querySelector(`[data-panel="${panel.id}"]`);
      const controls = root.querySelector(".controls");
      if (controls) controls.innerHTML = inspectorControls(panel);
    }
    main.querySelectorAll(".editor-feedback").forEach(feedback => { feedback.hidden = true; });
    paint();
  });
}


function calculatorNumber(text) {
  const source = text.toLowerCase().replaceAll("−", "-").replaceAll("×", "*").replaceAll("÷", "/").replace(/\s/g, "");
  if (!source || source.length > 160) return NaN;
  const tokens = source.match(/(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?|sin|cos|pi|π|[()+*/-]/g) || [];
  if (tokens.join("") !== source) return NaN;
  let cursor = 0;

  function take(token) {
    if (tokens[cursor] !== token) return false;
    cursor++;
    return true;
  }

  function group() {
    if (!take("(")) return NaN;
    const value = sum();
    return take(")") ? value : NaN;
  }

  function factor() {
    if (take("+")) return factor();
    if (take("-")) return -factor();
    if (take("sin")) return Math.sin(group());
    if (take("cos")) return Math.cos(group());
    if (take("π") || take("pi")) return Math.PI;
    if (tokens[cursor] === "(") return group();
    const token = tokens[cursor];
    if (!token || !/^[\d.]/.test(token)) return NaN;
    cursor++;
    return Number(token);
  }

  function product() {
    let value = factor();
    while (cursor < tokens.length) {
      if (take("*")) value *= factor();
      else if (take("/")) value /= factor();
      else if (["π", "pi", "sin", "cos", "("].includes(tokens[cursor])) value *= factor();
      else break;
    }
    return value;
  }

  function sum() {
    let value = product();
    while (cursor < tokens.length) {
      if (take("+")) value += product();
      else if (take("-")) value -= product();
      else break;
    }
    return value;
  }

  const value = sum();
  return cursor === tokens.length && Number.isFinite(value) ? value : NaN;
}

const calculatorKeys = [
  ["sin(", "sin", "Sine"], ["cos(", "cos", "Cosine"], ["π", "π"], ["(", "("], [")", ")"],
  ["7", "7"], ["8", "8"], ["9", "9"], ["/", "÷", "Divide"], ["backspace", "⌫", "Backspace"],
  ["4", "4"], ["5", "5"], ["6", "6"], ["*", "×", "Multiply"], ["clear", "Clear", "Clear entry"],
  ["1", "1"], ["2", "2"], ["3", "3"], ["-", "−", "Minus"], ["next", "Next", "Next matrix entry"],
  ["0", "0"], [".", "."], ["+", "+"], ["evaluate", "=", "Evaluate entry"],
];

function calculatorMarkup() {
  return `<details class="matrix-calculator" open>
    <summary>Matrix calculator</summary>
    <p class="calculator-caption"><span class="calculator-selection" aria-live="polite"></span> · Angles in radians</p>
    <div class="calculator-keys" role="group" aria-label="Calculator keypad">${calculatorKeys.map(([key, label, name]) =>
      `<button type="button" class="text-button" data-calculator-key="${key}"${name ? ` aria-label="${name}"` : ""}>${label}</button>`).join("")}</div>
  </details>`;
}

function bindCalculator(form) {
  const calculator = form.querySelector(".matrix-calculator");
  if (!calculator) return;
  const entries = [...form.querySelectorAll(".answer-matrix input")];
  const selection = calculator.querySelector(".calculator-selection");
  const feedback = form.querySelector(".feedback");
  let index = 0;

  function select(next) {
    entries[index].classList.remove("calculator-target");
    index = next;
    entries[index].classList.add("calculator-target");
    selection.textContent = `Row ${1 + Math.floor(index / 2)}, column ${1 + index % 2}`;
  }

  entries.forEach((entry, i) => entry.addEventListener("focus", () => select(i)));
  select(0);

  calculator.addEventListener("click", event => {
    const button = event.target.closest("[data-calculator-key]");
    if (!button) return;
    const key = button.dataset.calculatorKey;
    const entry = entries[index];
    const start = entry.selectionStart;
    const end = entry.selectionEnd;

    if (key === "next") {
      select((index + 1) % entries.length);
      entries[index].setSelectionRange(entries[index].value.length, entries[index].value.length);
      return;
    }
    if (key === "evaluate") {
      const value = calculatorNumber(entry.value);
      if (!Number.isFinite(value)) {
        feedback.classList.add("incorrect");
        feedback.textContent = "Enter a complete expression before evaluating it.";
        return;
      }
      entry.value = String(Number(value.toPrecision(12)));
    } else if (key === "clear") {
      entry.value = "";
    } else if (key === "backspace") {
      entry.setRangeText("", start === end ? Math.max(0, start - 1) : start, end, "end");
    } else {
      entry.setRangeText(key, start, end, "end");
    }
    entry.dispatchEvent(new Event("input", { bubbles: true }));
  });
}

function challengeInputs() {
  if (section.kind === "matrix") {
    const entries = `<div class="matrix editable answer-matrix" style="--matrix-size:2" role="group" aria-label="Your matrix">
      ${Array.from({ length: 4 }, (_, i) => `<input type="text" name="entry${i}" inputmode="text" placeholder="0" autocomplete="off"
        aria-label="Answer row ${1 + Math.floor(i / 2)}, column ${1 + i % 2}" required>`).join("")}
    </div>`;
    return section.calculator ? `<div class="calculator-answer">${entries}${calculatorMarkup()}</div>` : entries;
  }
  if (section.kind === "eigen-examples") {
    return `<div class="eigen-answer-grid">${[[1.5, .55], [1]].map((values, example) => `
      <fieldset>
        <legend>Example ${example + 1}</legend>
        <label class="diagonalizable">Diagonalizable?
          <select name="diagonal${example}" required><option value="">Choose</option><option value="yes">Yes</option><option value="no">No</option></select>
        </label>
        ${values.map((value, i) => `<div class="multiplicities" role="group" aria-label="Eigenvalue ${value}">
          <strong>λ = ${value}</strong>
          ${["Algebraic", "Geometric"].map(kind => `<label>${kind}<input type="number" min="1" max="2" step="1" name="${example}-${i}-${kind}" required></label>`).join("")}
        </div>`).join("")}
      </fieldset>`).join("")}</div>`;
  }
  return '<label class="short-answer"><span>Your answer</span><input type="number" inputmode="numeric" name="number" required></label>';
}

function checkAnswer(form) {
  if (section.kind === "eigen-examples") {
    if (form.get("diagonal0") !== "yes" || form.get("diagonal1") !== "no") {
      return "Try again. Compare how many independent eigenvectors each example can supply.";
    }
    const expected = { "0-0-Algebraic": 1, "0-0-Geometric": 1, "0-1-Algebraic": 1, "0-1-Geometric": 1,
      "1-0-Algebraic": 2, "1-0-Geometric": 1 };
    if (!Object.entries(expected).every(([key, value]) => Number(form.get(key)) === value)) return "Try again. " + section.hint;
    if (!hasDiagonalBasis(eigenCases[0], state.matrices.case0)) {
      return "Your classification and multiplicities are right. Use Example 1’s diagram to find a basis that makes its matrix diagonal.";
    }
    return "";
  }
  if (section.kind === "matrix") {
    const parse = section.calculator ? calculatorNumber : inputNumber;
    const entries = Array.from({ length: 4 }, (_, i) => parse(String(form.get("entry" + i))));
    if (!entries.every(Number.isFinite)) return section.calculator ?
      "Enter a valid expression in each cell. The calculator uses radians." :
      "Enter a number in each cell. You can use decimals, fractions, or multiples of π.";
    return section.answer([entries.slice(0, 2), entries.slice(2)]) ? "" : "Try again. " + section.hint;
  }
  return section.answer(Number(form.get("number"))) ? "" : "Try again. " + section.hint;
}

function bindChallenge() {
  const form = main.querySelector("#challenge-form");
  bindCalculator(form);
  form.querySelectorAll("[aria-controls]").forEach(button => {
    const content = document.getElementById(button.getAttribute("aria-controls"));
    button.addEventListener("click", () => {
      content.hidden = !content.hidden;
      button.setAttribute("aria-expanded", String(!content.hidden));
      if (content.id === "challenge-answer") button.textContent = content.hidden ? "Show answer" : "Hide answer";
    });
  });
  const feedback = form.querySelector(".feedback");
  form.addEventListener("input", () => { feedback.textContent = ""; });
  form.addEventListener("submit", event => {
    event.preventDefault();
    const error = checkAnswer(new FormData(form));
    feedback.classList.toggle("incorrect", Boolean(error));
    feedback.textContent = error || `Correct. ${section.why}`;
    if (!error) {
      completed.add(section.id);
      try {
        localStorage.setItem(storageKey, JSON.stringify([...completed]));
      } catch {
        // Keep the current session’s progress even if storage is blocked.
      }
      main.querySelector(".complete-pill").hidden = false;
      updateNavigation();
    }
  });
}

function adjacent(item, previous) {
  if (!item) return "<span></span>";
  const arrow = icon(previous ? "left" : "right");
  return `<a class="text-button" href="#${item.id}">${previous ? arrow : ""}${item.title}${previous ? "" : arrow}</a>`;
}


function route() {
  section = sections.find(item => `#${item.id}` === location.hash) || sections[0];
  const index = sections.indexOf(section);
  if (!states.has(section.id)) states.set(section.id, defaults());
  state = states.get(section.id);
  activePointer = null;
  setMenu(false);
  updateNavigation();
  document.title = `${section.title} · Linear Lab`;
  document.querySelector("#breadcrumb").innerHTML = `<span>Sections</span>${icon("right")}<strong>${section.title}</strong>`;

  const reference = customLessons.find(lesson => lesson.section === section);
  const panels = reference ? [] : section.id === "cayley-hamilton" ? [areaPanel, volumePanel, section] :
    section.id === "change-of-basis" ? [section, orthogonalPanel, orthogonal3DPanel] : [section];
  const exercise = section.kind === "eigen-examples";
  activePanels = exercise ? [...panels, eigenExercise] : panels;

  main.innerHTML = `
    <div class="lesson-intro">
      <h1 tabindex="-1">${section.title}</h1>
      <p>${section.intro}</p>
    </div>
    ${reference ? reference.markup() :
      `<div class="lesson-panels">${panels.map((panel, i) => panelMarkup(panel, i === 0)).join("")}</div>`}
    <section class="card challenge" aria-labelledby="challenge-title">
      <div class="challenge-header">
        <div class="heading-group"><span class="heading-icon">${icon("challenge")}</span><h2 id="challenge-title">Challenge question</h2></div>
        <span class="complete-pill" ${completed.has(section.id) ? "" : "hidden"}>Completed</span>
      </div>
      <p class="question" id="question">${section.question}</p>
      ${exercise ? panelMarkup(eigenExercise) : ""}
      <form id="challenge-form" aria-labelledby="question">
        ${challengeInputs()}
        <div class="challenge-actions">
          <button class="primary" type="submit">Check answer</button>
          <button class="text-button" type="button" aria-expanded="false" aria-controls="challenge-hint">Hint</button>
          <button class="text-button" type="button" aria-expanded="false" aria-controls="challenge-answer">Show answer</button>
        </div>
        <p class="feedback" role="status"></p>
        <p class="challenge-reveal" id="challenge-hint" hidden><strong>Hint</strong> ${section.hint}</p>
        <p class="challenge-reveal" id="challenge-answer" hidden><strong>Answer</strong> ${section.solution}</p>
      </form>
    </section>
    <footer class="lesson-footer">${adjacent(sections[index - 1], true)}${adjacent(sections[index + 1], false)}</footer>`;

  bindChallenge();
  if (reference) {
    main.onclick = main.oninput = null;
    reference.bind(main);
  } else {
    bindPlots();
    bindControls();
    paint();
  }
}

document.querySelector("#sections").addEventListener("click", event => {
  if (event.target.closest('[aria-current="page"]')) setMenu(false);
});
window.addEventListener("hashchange", () => {
  route();
  window.scrollTo(0, 0);
  main.querySelector("h1").focus({ preventScroll: true });
});
route();
