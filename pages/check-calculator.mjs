import assert from "node:assert/strict";
import { calculate } from "./build/web/src/disklab-pages.mjs";

const parameters = {
  d: 0.05, d0: 0.03, h1: 0.3, h0: 0.2, l1: 0.25,
  diskDiameter: 0.5, diskInnerDiameter: 0.4,
  mu: 0.9973997026506395, p: 0.3293788079931406,
  delta: 0.1, alpha: 0.9, a1: 0.05, b1: 0.1,
};
const request = {
  parameters,
  settings: { sigmaStart: 0, sigmaEnd: 2, sigmaStep: 0.05, preciseD: true },
};
const result = calculate(request);
assert.deepEqual(structuredClone(result), result);
assert.ok(Math.abs(result.mass - 46.875) < 1e-12);
assert.ok(Math.abs(result.inertia - 1.083984375) < 1e-12);
assert.equal(result.modes.length, 5);
assert.equal(result.curves.length, 5);

const scaled = calculate({
  ...request,
  parameters: {
    ...parameters, lr: 4, d: 0.2, d0: 0.12, h1: 1.2, h0: 0.8, l1: 1,
    diskDiameter: 2, diskInnerDiameter: 1.6,
  },
});
assert.equal(scaled.mass, result.mass);
assert.equal(scaled.inertia, result.inertia);
assert.deepEqual(scaled.curves, result.curves);
for (const [i, mode] of result.modes.entries()) {
  assert.deepEqual({ ...scaled.modes[i], betaR: scaled.modes[i].betaR * 4 }, mode);
}

const centered = calculate({
  ...request,
  parameters: {
    ...parameters, lr: 0.12, d: 0.015, d0: 0.005, h1: 0.1, h0: 0.02, l1: 0.06,
    diskDiameter: 0.15, diskInnerDiameter: 0.12,
  },
});
const centeredRoots = [1.023453846657, 1.195096916694, 9.460405548545, 9.464423587126, 15.706480053002];
assert.equal(centered.modes.length, centeredRoots.length);
for (const [i, mode] of centered.modes.entries()) {
  assert.ok(Math.abs(mode.beta - centeredRoots[i]) < 1e-10);
}

const wider = calculate({
  ...request,
  parameters: { ...parameters, lr: 1, d: 2, d0: 1, diskDiameter: 2, diskInnerDiameter: 1.5 },
  settings: { ...request.settings, preciseD: false },
});
assert.ok(Math.abs(wider.mass - 0.4) < 1e-12);
assert.ok(Math.abs(wider.inertia - 0.103) < 1e-12);
assert.equal(wider.modes.length, 5);

assert.ok(result.dPrecision.converged);
assert.ok(result.dPrecision.maxEstimatedError <= result.dPrecision.tolerance);
assert.equal(result.intersections.length, 1);
const [hit] = result.intersections;
assert.ok(hit.refined);
const timeScaleSquared = 2.1e11 * (parameters.d ** 2 - parameters.d0 ** 2) / (7800 * 16);
const speed = hit.rotationSpeed;
assert.ok(Math.abs(speed.inverseTimeSquared - timeScaleSquared) < 1e-10);
assert.ok(Math.abs(speed.timeScaleSeconds - 1 / Math.sqrt(timeScaleSquared)) < 1e-10);
assert.ok(Math.abs(speed.radiansPerSecond - hit.y * Math.sqrt(timeScaleSquared)) < 1e-10);
assert.ok(Math.abs(speed.revolutionsPerSecond - speed.radiansPerSecond / (2 * Math.PI)) < 1e-10);
const scaledSpeed = scaled.intersections[0].rotationSpeed;
assert.ok(Math.abs(scaledSpeed.inverseTimeSquared - speed.inverseTimeSquared / 16) < 1e-10);
assert.ok(Math.abs(scaledSpeed.radiansPerSecond - speed.radiansPerSecond / 4) < 1e-10);
assert.ok(Math.abs(hit.first.omega - hit.second.omega) < 1e-12);
assert.ok(Math.abs(hit.first.a0 - hit.second.a0) < 1e-11);
const d = hit.nonlinearD;
assert.ok(Math.abs(d.d12.real - (-0.006892378340608)) < 1e-9);
assert.ok(Math.abs(d.d21.real - (-0.105319169696638)) < 1e-9);
assert.ok(Math.abs(d.determinant.real - 0.004961405740571) < 1e-9);
assert.ok(Math.abs(d.determinant.imaginary - (-0.000772665996910)) < 1e-9);
assert.ok(Math.abs(d.determinantOfRealPart - 0.000522286659683) < 1e-9);
assert.ok(Math.abs(d.lambda1.real - 0.01051333316050391) < 1e-10);
assert.ok(Math.abs(d.lambda1.imaginary - (-0.03910528186831879)) < 1e-10);
assert.ok(Math.abs(d.lambda2.real - (-0.00019937478100379)) < 1e-10);
assert.ok(Math.abs(d.lambda2.imaginary - (-0.022507755557679247)) < 1e-10);
assert.throws(
  () => calculate({ ...request, parameters: { ...parameters, d0: parameters.d } }),
  /нулевое сечение вала/,
);
assert.throws(
  () => calculate({ ...request, settings: { ...request.settings, sigmaStart: 1e15, sigmaEnd: 1e15 + 1 } }),
  /Шаг σ слишком мал/,
);
assert.throws(
  () => calculate({ ...request, parameters: { ...parameters, d: 0.001, d0: 0 } }),
  (error) => {
    assert.ok(error instanceof Error);
    assert.equal(error.message, "Поиск корня не сошёлся");
    const points = structuredClone(error.determinant);
    assert.ok(points.length > 201);
    assert.equal(points[0].x, 0.001);
    assert.ok(points.every((p) => Number.isFinite(p.x) && Number.isFinite(p.y)));
    assert.ok(points.at(-201).y * points.at(-1).y < 0);
    return true;
  },
);
console.log("PASS: browser calculation, dimensional scaling, precise intersections, validation, and determinant diagnostics.");
