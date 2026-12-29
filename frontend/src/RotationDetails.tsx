import type { RotationSpeed } from "./types";

export function rotationRows(speed: RotationSpeed, refined?: boolean) {
  const sign = refined ? "=" : "≈";
  return [
    ["t₀⁻²", "=", speed.inverseTimeSquared, "с⁻²"],
    ["t₀", "=", speed.timeScaleSeconds ?? 1 / Math.sqrt(speed.inverseTimeSquared), "с"],
    ["Скорость вращения", sign, speed.radiansPerSecond, "рад/с"],
    ["Скорость вращения", sign, speed.revolutionsPerSecond, "об/с"],
  ] as const;
}

export function RotationDetails({ speed, refined }: { speed?: RotationSpeed | null; refined?: boolean }) {
  if (!speed) return null;
  return (
    <div className="intersection-parameters">
      {rotationRows(speed, refined).map(([label, sign, value, unit]) => (
        <p key={unit}>
          <strong>{label}</strong> {sign} <b>{value.toPrecision(8)}</b> {unit}
        </p>
      ))}
    </div>
  );
}
