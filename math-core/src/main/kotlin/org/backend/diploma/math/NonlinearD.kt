package org.backend.diploma.math

import kotlin.math.atan2
import kotlin.math.cos
import kotlin.math.hypot
import kotlin.math.pow
import kotlin.math.sin

data class ComplexCoefficient(val real: Double, val imaginary: Double = 0.0) {
    internal operator fun plus(other: ComplexCoefficient) =
        ComplexCoefficient(real + other.real, imaginary + other.imaginary)
    internal operator fun minus(other: ComplexCoefficient) =
        ComplexCoefficient(real - other.real, imaginary - other.imaginary)
    internal operator fun times(other: ComplexCoefficient) = ComplexCoefficient(
        real * other.real - imaginary * other.imaginary,
        real * other.imaginary + imaginary * other.real,
    )
    internal operator fun times(scale: Double) = ComplexCoefficient(real * scale, imaginary * scale)
    internal operator fun div(other: ComplexCoefficient): ComplexCoefficient {
        val scale = other.magnitude()
        return (this * (1 / scale)) * (other.conjugate() * (1 / scale))
    }
    internal fun conjugate() = ComplexCoefficient(real, -imaginary)
    internal fun magnitude() = hypot(real, imaginary)
    internal fun finite() = real.isFinite() && imaginary.isFinite()
}

data class NonlinearD(
    val d11: ComplexCoefficient, val d12: ComplexCoefficient,
    val d21: ComplexCoefficient, val d22: ComplexCoefficient,
    val determinant: ComplexCoefficient, val determinantOfRealPart: Double,
)

private data class Projection(
    val frequency: Double,
    val ec: Double,
    val es: Double,
    val vector: List<ComplexCoefficient>,
    val weighted: List<ComplexCoefficient>,
    val denominator: ComplexCoefficient,
)

private val zero = ComplexCoefficient(0.0)

private fun solveComplex(matrix: Array<Array<ComplexCoefficient>>, rhs: List<ComplexCoefficient>): List<ComplexCoefficient>? {
    val size = rhs.size
    val a = Array(size) { i -> matrix[i] + rhs[i] }
    for (i in 0 until size) {
        val pivot = (i until size).maxBy { a[it][i].magnitude() }
        val row = a[pivot]
        a[pivot] = a[i]
        a[i] = row
        if (!row[i].finite() || row[i].magnitude() == 0.0) return null
        for (j in i + 1 until size) {
            val ratio = a[j][i] / row[i]
            for (k in i + 1..size) a[j][k] -= ratio * row[k]
        }
    }
    val result = MutableList(size) { zero }
    for (i in size - 1 downTo 0) {
        var value = a[i][size]
        for (j in i + 1 until size) value -= a[i][j] * result[j]
        result[i] = value / a[i][i]
    }
    return result.takeIf { it.all(ComplexCoefficient::finite) }
}

private fun projection(index: Int, point: CurvePoint, frequencies: List<Double>,
                       a: Array<DoubleArray>, p: Parameters): Projection? {
    val sigma = point.sigma
    val shift = point.omega - sigma
    val factor = (p.p / hypot(sigma, p.p)).pow(p.alpha)
    val angle = atan2(sigma, p.p)
    val ec = factor * cos(angle)
    val es = factor * sin(angle)
    val n = frequencies.size
    val squares = frequencies.map { it * it }
    // Work in the unscaled symmetric matrix. The left projection is eᵀ.
    val matrix = Array(n) { i -> Array(n) { j ->
        val coupling = shift * point.a0 * a[i][j]
        if (i == j) ComplexCoefficient(squares[i] * (1 - p.mu * ec) - shift * shift,
                                       coupling - squares[i] * p.mu * es)
        else ComplexCoefficient(0.0, coupling)
    } }
    val remaining = frequencies.indices.filter { it != index }
    val reduced = Array(remaining.size) { i -> Array(remaining.size) { j ->
        matrix[remaining[i]][remaining[j]]
    } }
    val solution = solveComplex(reduced, remaining.map { matrix[it][index] * -1.0 }) ?: return null
    val full = solution.toMutableList().apply { add(index, ComplexCoefficient(1.0)) }
    val norm = full.fold(0.0) { acc, item -> hypot(acc, item.magnitude()) }
    val e = full.map { it * (1 / norm) }
    val weighted = e.mapIndexed { i, value -> if (i == index) value else value * (1 / squares[i]) }
    val de = e.indices.map { i ->
        e.indices.fold(zero) { acc, j ->
            val base = point.a0 * a[i][j]
            val entry = if (i == j) ComplexCoefficient(base + squares[i] * p.mu * ec,
                                                        -2 * shift - squares[i] * p.mu * es)
                        else ComplexCoefficient(base)
            acc + entry * e[j]
        }
    }
    val denominator = e.indices.fold(zero) { acc, i -> acc + e[i] * de[i] }
    val scale = de.fold(0.0) { acc, item -> hypot(acc, item.magnitude()) }
    if (!denominator.finite() || denominator.magnitude() <= 1e-12 * scale) return null
    return Projection(-shift, ec, es, e, weighted, denominator)
}

internal fun nonlinearD(
    hit: Intersection, frequencies: List<Double>, a: Array<DoubleArray>,
    p: Parameters, s11: Double, s12: Double,
    shape: (mode: Int, order: Int, x: Double, right: Boolean) -> Double,
): NonlinearD? {
    if (!hit.refined) return null
    val first = hit.first ?: return null
    val second = hit.second ?: return null
    val points = listOf(first, second)
    val modes = points.mapIndexed { index, point -> projection(index, point, frequencies, a, p) ?: return null }

    fun coefficient(target: Int, source: Int): ComplexCoefficient {
        val test = modes[target]
        val exciting = modes[source]
        val diagonal = target == source
        val profile = if (diagonal) test.weighted else exciting.vector
        val conjugate = if (diagonal) test.weighted else test.vector
        fun cubic(order: Int, x: Double, right: Boolean): ComplexCoefficient {
            var v = zero
            var w = zero
            var e = zero
            for (i in frequencies.indices) {
                val basis = shape(i, order, x, right)
                v += profile[i] * basis
                w += conjugate[i].conjugate() * basis
                e += test.vector[i] * basis
            }
            return v * v * w * e
        }
        fun component(order: Int, imaginary: Boolean): Double {
            fun sample(x: Double, right: Boolean): Double {
                val value = cubic(order, x, right)
                return if (imaginary) value.imaginary else value.real
            }
            return integrate(0.0, p.l1) { sample(it, false) } +
                integrate(p.l1, 1.0) { sample(it, true) }
        }
        val curvature = ComplexCoefficient(component(2, false), component(2, true))
        val damping = ComplexCoefficient(component(0, false), component(0, true)) +
            cubic(0, p.l1, true) * s12 + cubic(1, p.l1, true) * s11
        val memory = ComplexCoefficient(1 - p.mu * test.ec, -p.mu * test.es)
        val multiplier = if (diagonal) 1.0 else 2.0
        val dampingFactor = -multiplier * points[target].a0 * p.a1 * test.frequency *
            exciting.frequency * exciting.frequency
        return (curvature * memory * (-multiplier * p.b1) +
            damping * ComplexCoefficient(0.0, dampingFactor)) / test.denominator
    }

    // Preserve the Python index convention, where D21 is projected onto mode 1.
    val d11 = coefficient(0, 0)
    val d12 = coefficient(1, 0)
    val d21 = coefficient(0, 1)
    val d22 = coefficient(1, 1)
    val det = d11 * d22 - d12 * d21
    val realDet = d11.real * d22.real - d12.real * d21.real
    if (!realDet.isFinite() || !listOf(d11, d12, d21, d22, det).all(ComplexCoefficient::finite)) return null
    return NonlinearD(d11, d12, d21, d22, det, realDet)
}
