const assert = require("node:assert/strict");
const { test } = require("node:test");
const { analyzeBeam, analyzeComponent } = require("../static/js/analysis.js");

test("beam center point load returns symmetric reactions and exact maximum moment", () => {
  const result = analyzeBeam({
    length: 6,
    supports: { left: "pin", right: "simple" },
    loads: [{ type: "force", x: 3, fx: 0, fy: -1000 }],
  });

  assert.equal(result.beam_type, "isostatique");
  assert.ok(Math.abs(result.reactions.left.ry - 500) < 1e-8);
  assert.ok(Math.abs(result.reactions.right.ry - 500) < 1e-8);
  assert.ok(Math.abs(result.maxima.M.value - 1500) < 1e-8);
  assert.equal(result.intervals[0].N, "0");
});

test("beam with linearly varying distributed load preserves equilibrium", () => {
  const result = analyzeBeam({
    length: 6,
    supports: { left: "pin", right: "simple" },
    loads: [{ type: "distributed", start: 0, end: 6, q_start: 0, q_end: -1000 }],
  });

  assert.ok(Math.abs(result.reactions.left.ry - 1000) < 1e-7);
  assert.ok(Math.abs(result.reactions.right.ry - 2000) < 1e-7);
  assert.ok(result.checks.every((check) => check.passed));
});

test("beam handles axial forces, point moments, and intermediate supports", () => {
  const axial = analyzeBeam({
    length: 4,
    supports: { left: "pin", right: "simple" },
    loads: [{ type: "force", x: 2, fx: 250, fy: 0 }],
  });
  const couple = analyzeBeam({
    length: 4,
    supports: { left: "pin", right: "simple" },
    loads: [{ type: "moment", x: 2, moment: 100 }],
  });
  const intermediate = analyzeBeam({
    length: 6,
    supports: { left: "pin", right: "simple" },
    intermediate_supports: [{ x: 3, type: "simple" }],
    loads: [{ type: "force", x: 1.3, fx: 0, fy: -1000 }],
  });
  const momentJump = couple.diagrams.M.filter((point) => point.x === 2).map((point) => point.value);

  assert.ok(Math.abs(axial.reactions.left.rx + 250) < 1e-8);
  assert.ok(Math.abs(axial.maxima.N.value + 250) < 1e-8);
  assert.equal(momentJump.length, 2);
  assert.ok(Math.abs(momentJump[0] - 50) < 1e-8);
  assert.ok(Math.abs(momentJump[1] + 50) < 1e-8);
  assert.equal(intermediate.beam_type, "hyperstatique");
  assert.ok(Math.abs(intermediate.reactions.all.reduce((sum, item) => sum + item.ry, 0) - 1000) < 1e-7);
});

test("hyperstatic beam and unstable beam are distinguished", () => {
  const fixed = analyzeBeam({
    length: 6,
    supports: { left: "fixed", right: "fixed" },
    loads: [{ type: "distributed", start: 0, end: 6, q_start: -1000, q_end: -1000 }],
  });
  const unstable = analyzeBeam({
    length: 6,
    supports: { left: "simple", right: "none" },
    loads: [],
  });

  assert.equal(fixed.beam_type, "hyperstatique");
  assert.ok(Math.abs(fixed.reactions.left.ry - 3000) < 1e-6);
  assert.ok(Math.abs(fixed.maxima.M.value + 3000) < 1e-6);
  assert.equal(unstable.analysis_available, false);
});

test("component calculators return expected results and reject invalid input", () => {
  const slab = analyzeComponent({
    type: "slab",
    parameters: { span_m: 4, thickness_mm: 200, load_kPa: 5, E_GPa: 30 },
  });
  const moment = slab.results.find((item) => item.label === "Moment fléchissant maximal");
  const column = analyzeComponent({
    type: "column",
    parameters: { height_m: 3, effective_length_factor: 1, width_mm: 300, depth_mm: 400, E_GPa: 30, axial_load_kN: 500 },
  });

  assert.equal(moment.value, 10);
  assert.equal(column.type, "column");
  assert.throws(() => analyzeComponent({ type: "column", parameters: { height_m: 0 } }), /positive/);
  assert.throws(() => analyzeComponent({ type: "unknown", parameters: {} }), /inconnu/);
});

test("footing, wall, bracing, and retaining wall calculators preserve reference results", () => {
  const footing = analyzeComponent({
    type: "footing",
    parameters: { width_m: 2, length_m: 2, axial_load_kN: 400, moment_x_kNm: 0, moment_y_kNm: 20, allowable_pressure_kPa: 200 },
  });
  const wall = analyzeComponent({
    type: "wall",
    parameters: { height_m: 3, length_m: 3, thickness_mm: 200, E_GPa: 30, lateral_pressure_kPa: 10, top_force_kN: 0 },
  });
  const bracing = analyzeComponent({
    type: "bracing",
    parameters: { bay_width_m: 4, story_height_m: 3, brace_area_mm2: 2000, E_GPa: 200, horizontal_load_kN: 20 },
  });
  const retaining = analyzeComponent({
    type: "retaining",
    parameters: { height_m: 3, soil_unit_weight_kN_m3: 18, friction_angle_deg: 30, surcharge_kPa: 0, base_width_m: 3, wall_weight_kN_m: 150, weight_lever_arm_m: 1.5, base_friction_coefficient: 0.5 },
  });

  assert.equal(footing.results.find((item) => item.label === "Pression minimale aux angles").value, 85);
  assert.equal(wall.results.find((item) => item.label === "Moment à la base").value, 135);
  assert.equal(bracing.results.find((item) => item.label === "Effort axial dans la diagonale").value, 25);
  assert.equal(retaining.results.find((item) => item.label === "Poussée horizontale totale").value, 27);
});

test("frame solver satisfies global force equilibrium", () => {
  const frame = analyzeComponent({
    type: "frame",
    parameters: {
      bay_width_m: 5, story_height_m: 3,
      column_width_mm: 300, column_depth_mm: 400,
      beam_width_mm: 300, beam_depth_mm: 500,
      E_GPa: 30, horizontal_load_kN: 10, beam_load_kN_m: 10,
    },
  });

  assert.ok(frame.results.find((item) => item.label === "Déplacement horizontal maximal en tête").value > 0);
  assert.ok(Math.abs(frame.results.find((item) => item.label === "Réaction horizontale totale").value + 10) < 1e-6);
  assert.ok(Math.abs(frame.results.find((item) => item.label === "Réaction verticale totale").value - 50) < 1e-6);
  assert.ok(frame.checks.every((check) => check.passed));
});
