export type Parameters = {
  lr?: number;
  d: number;
  d0: number;
  h1: number;
  h0: number;
  l1: number;
  diskDiameter: number;
  diskInnerDiameter: number;
  mu: number;
  delta: number;
  p: number;
  alpha: number;
  a1: number;
  b1: number;
};
export type Settings = {
  sigmaStart: number;
  sigmaEnd: number;
  sigmaStep: number;
  preciseD?: boolean;
};
export type Request = { parameters: Parameters; settings: Settings };
export type Point = { x: number; y: number };
export type DeterminantSample = { x: number; y: number | null };
export class RootSearchError extends Error {
  constructor(message: string, readonly determinant: DeterminantSample[]) {
    super(message);
  }
}
export type CurvePoint = { a0: number; omega: number; sigma: number };
export type RotationSpeed = {
  inverseTimeSquared: number;
  timeScaleSeconds?: number | null;
  radiansPerSecond: number;
  revolutionsPerSecond: number;
};
export type ComplexCoefficient = { real: number; imaginary: number };
export type NonlinearD = {
  d11: ComplexCoefficient;
  d12: ComplexCoefficient;
  d21: ComplexCoefficient;
  d22: ComplexCoefficient;
  determinant: ComplexCoefficient;
  determinantOfRealPart: number;
  lambda1?: ComplexCoefficient | null;
  lambda2?: ComplexCoefficient | null;
};
export type Result = {
  modelVersion: string;
  request: Request;
  mass: number;
  inertia: number;
  modes: {
    number: number;
    beta: number;
    betaR?: number;
    omega: number;
    coefficients: number[];
    points: Point[];
  }[];
  curves: CurvePoint[][];
  intersections: (Point & {
    first?: CurvePoint | null;
    second?: CurvePoint | null;
    refined?: boolean;
    nonlinearD?: NonlinearD | null;
    rotationSpeed?: RotationSpeed | null;
  })[];
  determinant: Point[];
  warnings: string[];
  dPrecision?: {
    tolerance: number;
    maxEstimatedError: number;
    converged: boolean;
    pointsPerCurve: number[];
  } | null;
};
export type Run = {
  key: string;
  result: Result;
  createdAt: string;
  title?: string;
  comment?: string;
  savedId?: string;
};
export const initial: Request = {
  parameters: {
    lr: 0.12,
    d: 0.0036,
    d0: 0,
    h1: 0.006,
    h0: 0,
    l1: 0.06,
    diskDiameter: 0.006,
    diskInnerDiameter: 0.0036,
    mu: 0.9954634595818654,
    delta: 0.1,
    p: 0.25624693923183156,
    alpha: 0.9,
    a1: 0.05,
    b1: 0.1,
  },
  settings: { sigmaStart: 0, sigmaEnd: 200, sigmaStep: 0.05 },
};
export const labels: Record<keyof Parameters, string> = {
  lr: "lᵣ",
  d: "d",
  d0: "d₀",
  h1: "h₁",
  h0: "h₀",
  l1: "l₁",
  diskDiameter: "D",
  diskInnerDiameter: "D₀",
  mu: "μ",
  delta: "δ",
  p: "p",
  alpha: "α",
  a1: "a₁",
  b1: "b₁",
};
