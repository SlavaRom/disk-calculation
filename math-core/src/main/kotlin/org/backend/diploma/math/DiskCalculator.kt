package org.backend.diploma.math

import kotlin.math.*

private const val BETA_START = 0.001
private const val BETA_STEP = 0.01
private const val BETA_LIMIT = 40.0
private const val MODE_COUNT = 5

// No Spring, persistence or plotting dependencies in this module.
data class Parameters(
    val d: Double, val d0: Double, val h1: Double, val h0: Double,
    val l1: Double, val diskDiameter: Double, val diskInnerDiameter: Double, val mu: Double,
    val delta: Double, val p: Double, val alpha: Double, val a1: Double, val b1: Double,
    val lr: Double = 1.0
)
data class Settings(val sigmaStart: Double = 0.0, val sigmaEnd: Double = 50.0, val sigmaStep: Double = 0.05,
                    val preciseD: Boolean = false)
data class DPrecision(val tolerance: Double, val maxEstimatedError: Double, val converged: Boolean,
                      val pointsPerCurve: List<Int>)
data class CalculationRequest(val parameters: Parameters, val settings: Settings = Settings())
data class Point(val x: Double, val y: Double)
data class CurvePoint(val a0: Double, val omega: Double, val sigma: Double)
data class RotationSpeed(
    val inverseTimeSquared: Double,
    val radiansPerSecond: Double,
    val revolutionsPerSecond: Double,
    val timeScaleSeconds: Double? = null,
)
data class Intersection(val x: Double, val y: Double, val first: CurvePoint? = null,
                        val second: CurvePoint? = null, val refined: Boolean = false,
                        val nonlinearD: NonlinearD? = null, val rotationSpeed: RotationSpeed? = null)
data class Mode(val number: Int, val beta: Double, val omega: Double, val coefficients: List<Double>, val points: List<Point>, val betaR: Double = beta)
data class CalculationResult(
    val modelVersion: String = "solid-disk-v4-dimensional-length",
    val request: CalculationRequest, val mass: Double, val inertia: Double,
    val modes: List<Mode>, val curves: List<List<CurvePoint>>, val intersections: List<Intersection>,
    val determinant: List<Point>, val warnings: List<String>, val dPrecision: DPrecision? = null
)

open class CalculationException(message: String) : IllegalArgumentException(message)

data class DeterminantSample(val x: Double, val y: Double?)
class RootSearchException(message: String, val determinant: List<DeterminantSample>) : CalculationException(message)

class DiskCalculator {
    private enum class Reflection(val sign: Double) { EVEN(1.0), ODD(-1.0) }
    private data class Eigenvalue(val beta: Double, val reflection: Reflection? = null)

    fun calculate(request: CalculationRequest): CalculationResult {
        val input = request.parameters
        val length = input.lr
        require(length.isFinite() && length > 0) { "Длина вала lr должна быть конечной и положительной" }
        val normalized = input.copy(
            d = input.d / length, d0 = input.d0 / length,
            h1 = input.h1 / length, h0 = input.h0 / length,
            l1 = input.l1 / length,
            diskDiameter = input.diskDiameter / length,
            diskInnerDiameter = input.diskInnerDiameter / length,
        )
        validate(normalized, request.settings)
        return Model(request, normalized).calculate()
    }

    private fun validate(p: Parameters, s: Settings) {
        val values = listOf(p.d,p.d0,p.h1,p.h0,p.l1,p.diskDiameter,p.diskInnerDiameter,p.mu,p.delta,p.p,p.alpha,p.a1,p.b1,
            s.sigmaStart,s.sigmaEnd,s.sigmaStep)
        require(values.all { it.isFinite() }) { "Все параметры должны быть конечными числами" }
        require(p.d0 >= 0 && p.d0 <= p.d) { "Нужно 0 ≤ d0 ≤ d" }
        require(p.diskInnerDiameter >= 0 && p.diskInnerDiameter <= p.diskDiameter) { "Нужно 0 ≤ D0 ≤ D" }
        require(p.h0 >= 0 && p.h0 <= p.h1 && p.h1 < 1) { "Нужно 0 ≤ h0 ≤ h1 < lr" }
        require(p.d*p.d-p.d0*p.d0 > 0) { "Расчёт невозможен: d² − d0² = 0 (нулевое сечение вала)" }
        require(p.l1 > 0 && p.l1 < 1) { "Нужно 0 < l1 < lr" }
        require(p.p > 0) { "Параметр p должен быть положительным" }
        require(s.sigmaStart >= 0 && s.sigmaEnd > s.sigmaStart) { "Нужно 0 ≤ начало sigma < конец sigma" }
        require(s.sigmaStep > 0 && (s.sigmaEnd-s.sigmaStart)/s.sigmaStep <= 5000) { "Допустимо не более 5001 точки sigma" }
        require(values.all { it >= 0 }) { "Все параметры должны быть не меньше нуля" }
    }

    private class Model(val request: CalculationRequest, val p: Parameters) {
        val mass = p.diskDiameter.pow(2) * p.h1 / (p.d.pow(2) - p.d0.pow(2))
        val inertia = mass * (p.h1.pow(2) / 12 + p.diskDiameter.pow(2) / 16)
        val s11 = 2*PI*p.diskDiameter*p.h1
        val s12 = 2*p.diskDiameter*p.h1/p.d

        fun s(i: Int, x: Double): Double = when(i) {
            1 -> (cosh(x)+cos(x))/2
            2 -> (sinh(x)+sin(x))/2
            3 -> (cosh(x)-cos(x))/2
            else -> (sinh(x)-sin(x))/2
        }
        fun matrix(b: Double): Array<DoubleArray> {
            val t=b*p.l1; val b2=b*b; val b3=b2*b; val b4=b3*b
            return arrayOf(
                doubleArrayOf(s(3,t)/b2,s(4,t)/b3,-s(1,t),-s(2,t)/b,-s(3,t)/b2,-s(4,t)/b3),
                doubleArrayOf(s(2,t)/b,s(3,t)/b2,-b*s(4,t),-s(1,t),-s(2,t)/b,-s(3,t)/b2),
                doubleArrayOf((s(1,t)-inertia*b3*s(2,t))/b4,(s(2,t)/b-inertia*b2*s(3,t))/b4,-b2*s(3,t)/b4,-b*s(4,t)/b4,-s(1,t)/b4,-s(2,t)/b/b4),
                doubleArrayOf((b*s(4,t)+mass*b2*s(3,t))/b4,(s(1,t)+mass*b*s(4,t))/b4,-b3*s(2,t)/b4,-b2*s(3,t)/b4,-b*s(4,t)/b4,-s(1,t)/b4),
                doubleArrayOf(0.0,0.0,s(1,b),s(2,b)/b,s(3,b)/b2,s(4,b)/b3),
                doubleArrayOf(0.0,0.0,b*s(4,b),s(1,b),s(2,b)/b,s(3,b)/b2)
            )
        }
        fun equation(b: Double) = determinant(matrix(b))

        private fun eigenvalues(): List<Eigenvalue> {
            if (p.l1 != 0.5) return roots().map { Eigenvalue(it) }
            val spectrum = Reflection.entries.flatMap { centeredRoots(it) }.sortedBy { it.beta }
            if (spectrum.size < MODE_COUNT) throw missingRoots()
            return spectrum.take(MODE_COUNT)
        }

        // The clamped half-span gives separate characteristic equations for even
        // and odd modes. Dividing by cosh(t) avoids large hyperbolic products.
        private fun centeredEquation(beta: Double, reflection: Reflection): Double {
            val t = beta / 2
            val cosine = cos(t)
            val hyperbolicCosine = cosh(t)
            val difference = if (t < 0.1) {
                val t4 = t.pow(4)
                t4 * (-1.0 / 6 + t4 / 2520) / hyperbolicCosine
            } else {
                cosine - 1 / hyperbolicCosine
            }
            val mixedTerm = tanh(t) * cosine
            return when (reflection) {
                Reflection.EVEN -> sin(t) + mixedTerm + mass * beta / 2 * difference
                Reflection.ODD -> sin(t) - mixedTerm + inertia * beta.pow(3) / 2 * difference
            }
        }

        private fun centeredRoots(reflection: Reflection): List<Eigenvalue> {
            val roots = mutableListOf<Eigenvalue>()
            var left = BETA_START
            var fLeft = centeredEquation(left, reflection)
            if (fLeft == 0.0) roots.add(Eigenvalue(left, reflection))
            for (step in 1 until (BETA_LIMIT / BETA_STEP).toInt()) {
                val right = step * BETA_STEP
                val fRight = centeredEquation(right, reflection)
                if (!fLeft.isFinite() || !fRight.isFinite()) {
                    throw rootSearchFailure("Неустойчивый определитель", right, left)
                }
                if (fRight == 0.0) {
                    roots.add(Eigenvalue(right, reflection))
                } else if (fLeft != 0.0 && sign(fLeft) != sign(fRight)) {
                    var lo = left
                    var hi = right
                    while (hi - lo > 1e-13 * max(1.0, hi)) {
                        val mid = (lo + hi) / 2
                        val f = centeredEquation(mid, reflection)
                        if (sign(fLeft) == sign(f)) lo = mid else hi = mid
                    }
                    roots.add(Eigenvalue((lo + hi) / 2, reflection))
                }
                if (roots.size == MODE_COUNT) break
                left = right
                fLeft = fRight
            }
            return roots
        }

        private fun roots(): List<Double> {
            val roots = mutableListOf<Double>()
            var left=BETA_START; var right=BETA_STEP
            // Bound the original unbounded scan to avoid hanging on unsupported inputs.
            while (roots.size < MODE_COUNT && right < BETA_LIMIT) {
                var lo=left; var hi=right
                if (sign(equation(lo)) != sign(equation(hi))) {
                    var found: Double? = null
                    repeat(100) {
                        if (found == null) {
                            val mid=(lo+hi)/2; val f=equation(mid)
                            if (!f.isFinite()) throw rootSearchFailure("Неустойчивый определитель", right, left)
                            if (abs(f)<5e-10) found=mid
                            else if (sign(equation(lo)) != sign(f)) hi=mid else lo=mid
                        }
                    }
                    if (found == null) throw rootSearchFailure("Поиск корня не сошёлся", right, left)
                    if (found !in roots) roots.add(found)
                }
                left=right; right+=BETA_STEP
            }
            if (roots.size != MODE_COUNT) throw missingRoots()
            return roots
        }

        private fun missingRoots() = rootSearchFailure(
            "Не удалось найти пять простых корней при beta < 40. Проверьте параметры; кратные корни не поддерживаются.",
            BETA_LIMIT,
        )

        private fun rootSearchFailure(message: String, end: Double, detailStart: Double? = null): RootSearchException {
            val samples = buildList {
                val overviewEnd = detailStart ?: end
                val steps = ceil((overviewEnd - BETA_START) / BETA_STEP).toInt()
                for (i in 0 until steps) {
                    add(determinantSample(BETA_START + (overviewEnd - BETA_START) * i / steps))
                }
                if (detailStart != null) {
                    for (i in 0 until 200) {
                        add(determinantSample(detailStart + (end - detailStart) * i / 200))
                    }
                }
                add(determinantSample(end))
            }
            return RootSearchException(message, samples)
        }

        private fun determinantSample(beta: Double) = DeterminantSample(beta, equation(beta).takeIf { it.isFinite() })
        fun coefficients(b: Double): DoubleArray {
            val a=matrix(b); var best=-1.0; var row=0; var column=0
            for(i in 0..5) for(j in 0..5) {
                val d=abs(determinant(minor(a,i,j)))
                if(d>best) { best=d; row=i; column=j }
            }
            val rhs=(0..5).filter { it!=row }.map { -a[it][column] }.toDoubleArray()
            val red=solve(minor(a,row,column),rhs)
            var k=0
            return DoubleArray(6) { if(it==column) 1.0 else red[k++] }
        }
        private fun centeredCoefficients(b: Double, reflection: Reflection): DoubleArray {
            val t = b / 2
            // The even mode has zero slope at the disk and the odd mode has
            // zero displacement. Normalize the resulting pair of left coefficients.
            val (a, c) = when (reflection) {
                Reflection.EVEN -> s(3, t) / b to -s(2, t)
                Reflection.ODD -> s(4, t) / b to -s(3, t)
            }
            val scale = hypot(a, c)
            val c0 = a / scale
            val c1 = c / scale
            val sign = reflection.sign
            // Keep the published right coefficients in the existing basis at x=0.
            return doubleArrayOf(
                c0, c1,
                sign * leftValue(b, c0, c1, 1.0),
                -sign * leftSlope(b, c0, c1, 1.0),
                sign * (c0 * s(1, b) + c1 * s(2, b) / b),
                -sign * (c0 * b * s(4, b) + c1 * s(1, b)),
            )
        }

        private fun leftValue(b: Double, c0: Double, c1: Double, x: Double) =
            c0 * s(3, b*x) / (b*b) + c1 * s(4, b*x) / (b*b*b)

        private fun leftSlope(b: Double, c0: Double, c1: Double, x: Double) =
            c0 * s(2, b*x) / b + c1 * s(3, b*x) / (b*b)

        private fun value(root: Eigenvalue, c: DoubleArray, x: Double): Double {
            val b = root.beta
            if (x < p.l1) return leftValue(b, c[0], c[1], x)
            // Evaluate the reflected half-span directly near the right clamp.
            root.reflection?.let { return it.sign * leftValue(b, c[0], c[1], 1 - x) }
            val t = b*x
            return c[2]*s(1,t)+c[3]*s(2,t)/b+c[4]*s(3,t)/(b*b)+c[5]*s(4,t)/(b*b*b)
        }
        private fun product(b: Eigenvalue,c: DoubleArray,bb: Eigenvalue,cc: DoubleArray): Double =
            integrate(0.0,p.l1) { value(b,c,it)*value(bb,cc,it) } + integrate(p.l1,1.0) { value(b,c,it)*value(bb,cc,it) }

        private fun shape(root: Eigenvalue, c: DoubleArray, order: Int, x: Double, right: Boolean): Double {
            val b = root.beta
            fun left(at: Double) = when (order) {
                0 -> leftValue(b, c[0], c[1], at)
                1 -> leftSlope(b, c[0], c[1], at)
                else -> c[0]*s(1,b*at) + c[1]*s(2,b*at)/b
            }
            if (!right) return left(x)
            root.reflection?.let {
                return it.sign * (if (order == 1) -1 else 1) * left(1 - x)
            }
            val t = b*x
            return when (order) {
                0 -> c[2]*s(1,t) + c[3]*s(2,t)/b + c[4]*s(3,t)/(b*b) + c[5]*s(4,t)/(b*b*b)
                1 -> c[2]*b*s(4,t) + c[3]*s(1,t) + c[4]*s(2,t)/b + c[5]*s(3,t)/(b*b)
                else -> c[2]*b*b*s(3,t) + c[3]*b*s(4,t) + c[4]*s(1,t) + c[5]*s(2,t)/b
            }
        }

        fun calculate(): CalculationResult {
            val roots = eigenvalues()
            val bs = roots.map { it.beta }
            val cs=roots.map { root ->
                val b = root.beta
                val c = root.reflection?.let { centeredCoefficients(b, it) } ?: coefficients(b)
                val norm=product(root,c,root,c)+mass*leftValue(b,c[0],c[1],p.l1).pow(2)+inertia*leftSlope(b,c[0],c[1],p.l1).pow(2)
                if(norm<=0 || !norm.isFinite()) throw CalculationException("Невозможно нормировать собственную функцию")
                c.map { it/sqrt(norm) }.toDoubleArray()
            }
            val a=Array(5) { i -> DoubleArray(5) { j ->
                product(roots[i],cs[i],roots[j],cs[j]) +
                    s12*leftValue(bs[i],cs[i][0],cs[i][1],p.l1)*leftValue(bs[j],cs[j][0],cs[j][1],p.l1) +
                    s11*leftSlope(bs[i],cs[i][0],cs[i][1],p.l1)*leftSlope(bs[j],cs[j][0],cs[j][1],p.l1)
            } }
            val modes=bs.mapIndexed { i,b ->
                val xs=((0..1000).map { it/1000.0 }+p.l1).distinct().sorted()
                Mode(i+1,b,b*b,cs[i].toList(),xs.map { Point(it,value(roots[i],cs[i],it)) }, betaR = b / request.parameters.lr)
            }
            val sigma=mutableListOf<Double>(); var v=request.settings.sigmaStart
            while(v <= request.settings.sigmaEnd) { sigma.add(v); v+=request.settings.sigmaStep }
            // The first coarse interval contains the lower branch. Evaluate
            // additional sigma values directly, with more resolution near zero.
            // Retain every original sigma sample for compatibility checks.
            val denseSigma = (sigma + (1 until 1024).map { j ->
                request.settings.sigmaStart + minOf(request.settings.sigmaStep,
                    request.settings.sigmaEnd-request.settings.sigmaStart)*(j/1024.0).pow(3)
            }).distinct().sorted()
            fun curvePoint(i: Int, sig: Double): CurvePoint {
                val b=bs[i]
                val factor=p.p.pow(p.alpha)/(sig*sig+p.p*p.p).pow(p.alpha/2)
                val ec=factor*cos(atan(sig/p.p)); val es=factor*sin(atan(sig/p.p))
                val square=(b*b).pow(2)*(1-p.mu*ec)
                if(square <= 0 || !square.isFinite()) throw CalculationException("Недействительный корень в расчёте кривых при sigma=$sig")
                val shift=sqrt(square)
                // Original main resets a0_prev and bigOmega_prev to [0] at every sigma.
                // Consequently Phi_1=0 (all off-diagonal entries vanish). fsolve solves
                // two affine equations, reproduced directly without changing their roots.
                val a0=(b*b).pow(2)*p.mu*es/shift/a[i][i]
                return CurvePoint(a0,sig+shift,sig)
            }
            val adaptive = if(request.settings.preciseD) bs.indices.map { i ->
                adaptiveCurve((denseSigma + request.settings.sigmaEnd).distinct().sorted()) { curvePoint(i,it) }
            } else null
            val curves=adaptive?.map { it.points } ?: bs.indices.map { i -> denseSigma.map { curvePoint(i,it) } }
            val precision=adaptive?.let { results -> DPrecision(1e-7,results.maxOf { it.error },
                results.all { it.converged },results.map { it.points.size }) }
            // The normalized diameters already contribute two powers of lr.
            val shaftSection = (p.d - p.d0) * (p.d + p.d0)
            val length = request.parameters.lr
            val inverseTimeSquared = 2.1e11 / (7800.0 * 16) * shaftSection / length / length
            val t0 = 1 / sqrt(inverseTimeSquared)
            val hits=intersections(curves[0],curves[1]) { s1,s2 ->
                refineIntersection(s1,s2,request.settings.sigmaStart..request.settings.sigmaEnd,
                    { curvePoint(0,it) },{ curvePoint(1,it) },
                    if(request.settings.preciseD) 1e-12 else 1e-10)
            }.map { hit ->
                val radiansPerSecond = hit.y / t0
                val rotationSpeed = if (inverseTimeSquared.isFinite() && inverseTimeSquared > 0 && radiansPerSecond.isFinite()) {
                    RotationSpeed(inverseTimeSquared, radiansPerSecond, radiansPerSecond / (2 * PI), timeScaleSeconds = t0)
                } else null
                val matrix = nonlinearD(hit, modes.map { it.omega }, a, p, s11, s12) { i, order, x, right ->
                    shape(roots[i], cs[i], order, x, right)
                }
                hit.copy(nonlinearD = matrix, rotationSpeed = rotationSpeed)
            }
            val det=(10..2499).map { val b=it/100.0; Point(b,equation(b)) }
            val warnings=listOf(
                "Спектр и D-разбиение рассчитаны в безразмерных координатах. Кратные корни и нелинейные коэффициенты в этот режим не входят.",
                "D0, D1, D2 построены геометрически по первым двум кривым, как в Python.",
                "a1 и b1 используются в нелинейной матрице D, а delta — в расчёте коэффициентов λ. Эти параметры не меняют геометрию кривых.",
                "Нижняя ветвь дополнительно рассчитана по формулам на частой сетке sigma. Подсказки показывают расчётные значения."
            )
            if(modes.any { m -> !m.betaR.isFinite() || m.points.any { !it.y.isFinite() } } || curves.any { c -> c.any { !it.a0.isFinite() || !it.omega.isFinite() } })
                throw CalculationException("Получены нечисловые результаты")
            return CalculationResult(request=request,mass=mass,inertia=inertia,modes=modes,curves=curves,intersections=hits,determinant=det,warnings=warnings,dPrecision=precision)
        }
    }
}

internal fun minor(a: Array<DoubleArray>,row: Int,col: Int): Array<DoubleArray> = a.indices.filter { it!=row }.map { i -> a[i].indices.filter { it!=col }.map { a[i][it] }.toDoubleArray() }.toTypedArray()
internal fun determinant(input: Array<DoubleArray>): Double {
    val a=input.map { it.copyOf() }.toTypedArray(); var result=1.0
    for(i in a.indices) {
        val k=(i until a.size).maxBy { abs(a[it][i]) }
        if(a[k][i]==0.0) return 0.0
        if(k!=i) { val t=a[i]; a[i]=a[k]; a[k]=t; result=-result }
        val pivot=a[i][i]; result*=pivot
        for(j in i+1 until a.size) {
            val ratio=a[j][i]/pivot
            for(c in i+1 until a.size) a[j][c]-=ratio*a[i][c]
        }
    }
    return result
}
internal fun solve(input: Array<DoubleArray>,rhs: DoubleArray): DoubleArray {
    val a=input.mapIndexed { i,row -> row+rhs[i] }.toTypedArray(); val n=a.size
    for(i in 0 until n) {
        val k=(i until n).maxBy { abs(a[it][i]) }
        val t=a[i]; a[i]=a[k]; a[k]=t
        if(abs(a[i][i])<1e-300) throw CalculationException("Вырожденная система коэффициентов")
        for(j in i+1 until n) {
            val ratio=a[j][i]/a[i][i]
            for(c in i..n) a[j][c]-=ratio*a[i][c]
        }
    }
    val x=DoubleArray(n)
    for(i in n-1 downTo 0) { var v=a[i][n]; for(j in i+1 until n) v-=a[i][j]*x[j]; x[i]=v/a[i][i] }
    return x
}
// Composite Simpson on each side avoids integrating across the disk discontinuity.
internal fun integrate(left: Double,right: Double,f: (Double)->Double): Double {
    val n=1024; val h=(right-left)/n
    var sum=f(left)+f(right)
    for(i in 1 until n) sum+=(if(i%2==0) 2 else 4)*f(left+i*h)
    return sum*h/3
}
internal fun intersections(a: List<CurvePoint>,b: List<CurvePoint>,
    refine: ((Double,Double)->Intersection?)? = null): List<Intersection> {
    val result=mutableListOf<Intersection>()
    for(i in 0 until a.size-1) for(j in 0 until b.size-1) {
        val x=a[i]; val y=a[i+1]; val u=b[j]; val v=b[j+1]
        if(max(x.a0,y.a0)<min(u.a0,v.a0) || max(u.a0,v.a0)<min(x.a0,y.a0) || max(x.omega,y.omega)<min(u.omega,v.omega) || max(u.omega,v.omega)<min(x.omega,y.omega)) continue
        val rx=y.a0-x.a0; val ry=y.omega-x.omega; val sx=v.a0-u.a0; val sy=v.omega-u.omega
        val den=rx*sy-ry*sx
        if(abs(den)<1e-12) continue
        val qx=u.a0-x.a0; val qy=u.omega-x.omega
        val t=(qx*sy-qy*sx)/den; val w=(qx*ry-qy*rx)/den
        if(t < -1e-12 || t > 1+1e-12 || w < -1e-12 || w > 1+1e-12) continue
        val a0=x.a0+t*rx; val omega=x.omega+t*ry
        val sigma1=x.sigma+t*(y.sigma-x.sigma)
        val sigma2=u.sigma+w*(v.sigma-u.sigma)
        val hit=refine?.invoke(sigma1,sigma2) ?: Intersection(a0,omega,
            CurvePoint(a0,omega,sigma1),CurvePoint(a0,omega,sigma2))
        if(result.none { abs(it.x-hit.x)<1e-6 && abs(it.y-hit.y)<1e-6 }) result.add(hit)
    }
    return result
}


// Refine each crossing by solving the two original parametric curve equations.
// This calculates sigma independently for each curve rather than selecting the
// closest grid point or treating both curves as having the same parameter.
internal fun refineIntersection(initialFirst: Double, initialSecond: Double,
    range: ClosedFloatingPointRange<Double>, first: (Double)->CurvePoint,
    second: (Double)->CurvePoint, tolerance: Double = 1e-10): Intersection? {
    var s1=initialFirst.coerceIn(range.start,range.endInclusive)
    var s2=initialSecond.coerceIn(range.start,range.endInclusive)
    fun derivative(curve: (Double)->CurvePoint,s: Double): Pair<Double,Double> {
        val h=max(1e-8,abs(s)*1e-6)
        val lo=(s-h).coerceAtLeast(range.start); val hi=(s+h).coerceAtMost(range.endInclusive)
        val a=curve(lo); val b=curve(hi)
        return (b.a0-a.a0)/(hi-lo) to (b.omega-a.omega)/(hi-lo)
    }
    repeat(60) {
        val a=first(s1); val b=second(s2)
        val fx=a.a0-b.a0; val fy=a.omega-b.omega
        val sx=max(1.0,max(abs(a.a0),abs(b.a0)))
        val sy=max(1.0,max(abs(a.omega),abs(b.omega)))
        if(abs(fx)<=tolerance*sx && abs(fy)<=tolerance*sy)
            return Intersection((a.a0+b.a0)/2,(a.omega+b.omega)/2,a,b,true)
        val (ax,ay)=derivative(first,s1); val (bx,by)=derivative(second,s2)
        val det=bx*ay-ax*by
        if(!det.isFinite() || abs(det)<1e-20) return null
        val ds1=(-by*fx+bx*fy)/det
        val ds2=(ax*fy-ay*fx)/det
        val score=hypot(fx/sx,fy/sy)
        var factor=1.0; var accepted=false
        for(step in 0..20) {
            val n1=(s1-factor*ds1).coerceIn(range.start,range.endInclusive)
            val n2=(s2-factor*ds2).coerceIn(range.start,range.endInclusive)
            if(n1.isFinite() && n2.isFinite()) {
                val aa=first(n1); val bb=second(n2)
                if(hypot((aa.a0-bb.a0)/sx,(aa.omega-bb.omega)/sy)<score) {
                    s1=n1; s2=n2; accepted=true; break
                }
            }
            factor*=.5
        }
        if(!accepted) return null
    }
    return null
}

internal data class AdaptiveCurve(val points: List<CurvePoint>, val error: Double, val converged: Boolean)

// Check three interior points against each chord, refining only where necessary.
// The reported error estimates interpolation in scaled coordinates, not model error.
internal fun adaptiveCurve(seeds: List<Double>, tolerance: Double = 1e-7,
                           maxPoints: Int = 20000, curve: (Double)->CurvePoint): AdaptiveCurve {
    require(seeds.size >= 2 && seeds.zipWithNext().all { (a,b) -> a < b })
    require(tolerance > 0 && maxPoints >= seeds.size)
    val result=mutableListOf(curve(seeds.first()))
    var remainingSplits=maxPoints-seeds.size
    var error=0.0
    var converged=true
    fun segment(left: CurvePoint, right: CurvePoint, depth: Int) {
        val samples=listOf(.25,.5,.75).map { t ->
            t to curve(left.sigma+t*(right.sigma-left.sigma))
        }
        val estimate=samples.maxOf { (t,p) ->
            max(abs(p.a0-(left.a0+t*(right.a0-left.a0)))/max(1.0,max(abs(p.a0),max(abs(left.a0),abs(right.a0)))),
                abs(p.omega-(left.omega+t*(right.omega-left.omega)))/max(1.0,max(abs(p.omega),max(abs(left.omega),abs(right.omega)))))
        }
        val mid=samples[1].second
        if(estimate > tolerance && remainingSplits > 0 && depth < 24 && mid.sigma > left.sigma && mid.sigma < right.sigma) {
            remainingSplits--
            segment(left,mid,depth+1)
            segment(mid,right,depth+1)
        } else {
            error=max(error,estimate)
            if(estimate > tolerance) converged=false
            result.add(right)
        }
    }
    for(s in seeds.drop(1)) segment(result.last(),curve(s),0)
    return AdaptiveCurve(result,error,converged)
}
