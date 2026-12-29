import kotlin.js.ExperimentalJsExport
import kotlin.js.JsExport
import kotlin.js.json
import kotlin.math.ulp
import org.backend.diploma.math.CalculationRequest
import org.backend.diploma.math.ComplexCoefficient
import org.backend.diploma.math.CurvePoint
import org.backend.diploma.math.DiskCalculator
import org.backend.diploma.math.Parameters
import org.backend.diploma.math.Point
import org.backend.diploma.math.RootSearchException
import org.backend.diploma.math.Settings

@OptIn(ExperimentalJsExport::class)
@JsExport
fun calculate(input: dynamic): dynamic {
    val p = input.parameters
    val s = input.settings
    val settings = Settings(s.sigmaStart, s.sigmaEnd, s.sigmaStep, s.preciseD == true)
    // At large sigma values the next step can round back to the same Double.
    require(!settings.sigmaEnd.isFinite() || settings.sigmaStep > settings.sigmaEnd.ulp / 2) {
        "Шаг σ слишком мал для заданного конца диапазона. Уменьшите значения σ."
    }
    val parameters = Parameters(
        d = p.d, d0 = p.d0, h1 = p.h1, h0 = p.h0, l1 = p.l1,
        diskDiameter = p.diskDiameter, diskInnerDiameter = p.diskInnerDiameter,
        mu = p.mu, delta = p.delta, p = p.p, alpha = p.alpha, a1 = p.a1, b1 = p.b1,
        lr = (p.lr as Double?) ?: 1.0,
    )
    val result = try {
        DiskCalculator().calculate(CalculationRequest(parameters, settings))
    } catch (e: RootSearchException) {
        e.asDynamic().determinant = e.determinant.map { json("x" to it.x, "y" to it.y) }.toTypedArray()
        throw e
    }
    return json(
        "modelVersion" to result.modelVersion,
        "request" to input,
        "mass" to result.mass,
        "inertia" to result.inertia,
        "modes" to result.modes.map { mode ->
            json(
                "number" to mode.number,
                "beta" to mode.beta,
                "betaR" to mode.betaR,
                "omega" to mode.omega,
                "coefficients" to mode.coefficients.toTypedArray(),
                "points" to mode.points.map(Point::toJs).toTypedArray(),
            )
        }.toTypedArray(),
        "curves" to result.curves.map { curve ->
            curve.map(CurvePoint::toJs).toTypedArray()
        }.toTypedArray(),
        "intersections" to result.intersections.map { hit ->
            json(
                "x" to hit.x, "y" to hit.y, "refined" to hit.refined,
                "first" to hit.first?.toJs(), "second" to hit.second?.toJs(),
                "rotationSpeed" to hit.rotationSpeed?.let { speed ->
                    json(
                        "inverseTimeSquared" to speed.inverseTimeSquared,
                        "timeScaleSeconds" to speed.timeScaleSeconds,
                        "radiansPerSecond" to speed.radiansPerSecond,
                        "revolutionsPerSecond" to speed.revolutionsPerSecond,
                    )
                },
                "nonlinearD" to hit.nonlinearD?.let { d ->
                    json(
                        "d11" to d.d11.toJs(), "d12" to d.d12.toJs(),
                        "d21" to d.d21.toJs(), "d22" to d.d22.toJs(),
                        "determinant" to d.determinant.toJs(),
                        "determinantOfRealPart" to d.determinantOfRealPart,
                        "lambda1" to d.lambda1?.toJs(), "lambda2" to d.lambda2?.toJs(),
                    )
                },
            )
        }.toTypedArray(),
        "determinant" to result.determinant.map(Point::toJs).toTypedArray(),
        "warnings" to result.warnings.toTypedArray(),
        "dPrecision" to result.dPrecision?.let {
            json(
                "tolerance" to it.tolerance,
                "maxEstimatedError" to it.maxEstimatedError,
                "converged" to it.converged,
                "pointsPerCurve" to it.pointsPerCurve.toTypedArray(),
            )
        },
    )
}

private fun Point.toJs() = json("x" to x, "y" to y)
private fun ComplexCoefficient.toJs() = json("real" to real, "imaginary" to imaginary)
private fun CurvePoint.toJs() = json("a0" to a0, "omega" to omega, "sigma" to sigma)
