package org.backend.diploma.math

import kotlin.test.*
import org.junit.jupiter.api.Test

class DiskCalculatorTest {
    @Test fun `adaptive grid resolves curvature between endpoints and reports its limit`() {
        val curve: (Double)->CurvePoint = { s -> CurvePoint(s,s*s,s) }
        val refined=adaptiveCurve(listOf(0.0,1.0),1e-6,20000,curve)
        assertTrue(refined.converged)
        assertTrue(refined.error <= 1e-6)
        assertTrue(refined.points.size > 2)
        refined.points.zipWithNext().forEach { (a,b) ->
            val s=(a.sigma+b.sigma)/2
            assertTrue(kotlin.math.abs(s*s-(a.omega+b.omega)/2) <= 1e-6)
        }
        val limited=adaptiveCurve(listOf(0.0,1.0),1e-12,3,curve)
        assertFalse(limited.converged)
        assertEquals(3,limited.points.size)
    }
    @Test fun `precise D refines the crossing and includes range endpoints`() {
        val r=DiskCalculator().calculate(request.copy(
            parameters=request.parameters.copy(mu=.9973997026506395,p=.3293788079931406),
            settings=Settings(0.0,2.0,.05,preciseD=true)))
        val precision=assertNotNull(r.dPrecision)
        assertTrue(precision.converged)
        assertTrue(precision.maxEstimatedError <= precision.tolerance)
        r.curves.forEach {
            assertEquals(0.0,it.first().sigma)
            assertEquals(2.0,it.last().sigma)
            assertTrue(it.size <= 20000)
        }
        val hit=r.intersections.single()
        assertTrue(hit.refined)
        val first=assertNotNull(hit.first)
        val second=assertNotNull(hit.second)
        assertEquals(first.a0,second.a0,1e-11)
        assertEquals(first.omega,second.omega,1e-12)
        val d = assertNotNull(hit.nonlinearD)
        // The corrected Python calculation at this intersection.
        assertEquals(-0.006892378340608, d.d12.real, 1e-9)
        assertEquals(-0.105319169696638, d.d21.real, 1e-9)
        assertEquals(0.004961405740571, d.determinant.real, 1e-9)
        assertEquals(-0.000772665996910, d.determinant.imaginary, 1e-9)
        assertEquals(0.000522286659683, d.determinantOfRealPart, 1e-9)
        val lambda1 = assertNotNull(d.lambda1)
        val lambda2 = assertNotNull(d.lambda2)
        assertEquals(0.01051333316050391, lambda1.real, 1e-10)
        assertEquals(-0.03910528186831879, lambda1.imaginary, 1e-10)
        assertEquals(-0.00019937478100379, lambda2.real, 1e-10)
        assertEquals(-0.022507755557679247, lambda2.imaginary, 1e-10)
    }
    private val request=CalculationRequest(Parameters(.05,.03,.3,.3-.1,.25,.5,.4,.71,.1,.1,.9,.05,.1))

    @Test fun `centered disk resolves the first five modes including the close pair`() {
        val parameters = Parameters(
            lr = 0.12, d = 0.015, d0 = 0.005, h1 = 0.1, h0 = 0.02, l1 = 0.06,
            diskDiameter = 0.15, diskInnerDiameter = 0.12,
            mu = 0.9973997026506395, p = 0.3293788079931406,
            delta = 0.1, alpha = 0.9, a1 = 0.05, b1 = 0.1,
        )
        val result = DiskCalculator().calculate(CalculationRequest(parameters, Settings(sigmaEnd = 2.0)))
        val expected = listOf(1.023453846657, 1.195096916694, 9.460405548545, 9.464423587126, 15.706480053002)
        assertEquals(expected.size, result.modes.size)
        assertEquals(expected.size, result.curves.size)
        result.modes.forEachIndexed { index, mode ->
            assertEquals(expected[index], mode.beta, 1e-10)
            assertEquals(mode.beta / parameters.lr, mode.betaR)
            val reflection = if (index % 2 == 0) -1 else 1
            mode.points.zip(mode.points.asReversed()).forEach { (left, right) ->
                assertEquals(left.y, reflection * right.y, 1e-10)
            }
            assertEquals(0.0, mode.points.first().y)
            assertEquals(0.0, mode.points.last().y, 1e-12)
        }
    }

    @Test fun `failed bisection returns determinant from the start of the search with samples around the sign change`() {
        val error = assertFailsWith<RootSearchException> {
            DiskCalculator().calculate(request.copy(parameters = request.parameters.copy(d = 0.001, d0 = 0.0)))
        }
        assertEquals("Поиск корня не сошёлся", error.message)
        val samples = error.determinant
        assertEquals(0.001, samples.first().x)
        assertTrue(samples.zipWithNext().all { (a, b) -> a.x < b.x })
        val detailStart = samples[samples.size - 201]
        assertTrue(detailStart.x > samples.first().x)
        assertEquals(0.01, samples.last().x - detailStart.x, 1e-12)
        val left = assertNotNull(detailStart.y)
        val right = assertNotNull(samples.last().y)
        assertTrue((left < 0 && right > 0) || (left > 0 && right < 0))
    }
    @Test fun `negative material and model parameters are rejected before calculation`() {
        val p=request.parameters
        listOf(p.copy(mu=-.1),p.copy(delta=-.1),p.copy(alpha=-.1),p.copy(a1=-.1),p.copy(b1=-.1)).forEach { parameters ->
            val error=assertFailsWith<IllegalArgumentException> {
                DiskCalculator().calculate(request.copy(parameters=parameters))
            }
            assertEquals("Все параметры должны быть не меньше нуля",error.message)
        }
        // Zero is still valid for parameters whose model constraints allow it.
        val result=DiskCalculator().calculate(request.copy(parameters=p.copy(mu=0.0,delta=0.0,alpha=0.0,a1=0.0,b1=0.0)))
        assertEquals(5,result.modes.size)
    }
    @Test fun `diameter bounds reject negatives and reversed pairs`() {
        val calculator=DiskCalculator()
        listOf(-.1 to .5, .6 to .5).forEach { (inner,outer) ->
            val diskError=assertFailsWith<IllegalArgumentException> {
                calculator.calculate(request.copy(parameters=request.parameters.copy(diskInnerDiameter=inner,diskDiameter=outer)))
            }
            assertEquals("Нужно 0 ≤ D0 ≤ D",diskError.message)
            val shaftError=assertFailsWith<IllegalArgumentException> {
                calculator.calculate(request.copy(parameters=request.parameters.copy(d0=inner,d=outer)))
            }
            assertEquals("Нужно 0 ≤ d0 ≤ d",shaftError.message)
        }
    }
    @Test fun `diameters may equal or exceed the shaft length`() {
        val parameters = request.parameters.copy(
            lr = 1.0, d = 2.0, d0 = 1.0, diskDiameter = 2.0, diskInnerDiameter = 1.5,
        )
        val result = DiskCalculator().calculate(request.copy(parameters = parameters))
        assertEquals(0.4, result.mass, 1e-12)
        assertEquals(0.103, result.inertia, 1e-12)
        assertEquals(5, result.modes.size)
    }
    @Test fun `zero disk diameters are accepted`() {
        val result=DiskCalculator().calculate(request.copy(parameters=request.parameters.copy(diskInnerDiameter=0.0,diskDiameter=0.0)))
        assertEquals(0.0,result.mass)
        assertEquals(0.0,result.inertia)
        assertEquals(4.73004074, result.modes.first().beta, 2e-3)
    }
    @Test fun `equal shaft diameters explain the zero cross section`() {
        listOf(0.0,.05).forEach { diameter ->
            val error=assertFailsWith<IllegalArgumentException> {
                DiskCalculator().calculate(request.copy(parameters=request.parameters.copy(d=diameter,d0=diameter)))
            }
            assertEquals("Расчёт невозможен: d² − d0² = 0 (нулевое сечение вала)",error.message)
        }
    }
    @Test fun `zero disk thicknesses are accepted`() {
        val result=DiskCalculator().calculate(request.copy(parameters=request.parameters.copy(h1=0.0,h0=0.0)))
        assertEquals(0.0,result.mass)
        assertEquals(5,result.modes.size)
    }
    @Test fun `disk thickness bounds enforce zero less than h0 less than h1 less than one`() {
        val calculator=DiskCalculator()
        listOf(-.1 to .3, .4 to .3, .2 to 1.0, 0.0 to 1.1).forEach { (h0,h1) ->
            val error=assertFailsWith<IllegalArgumentException> {
                calculator.calculate(request.copy(parameters=request.parameters.copy(h0=h0,h1=h1)))
            }
            assertEquals("Нужно 0 ≤ h0 ≤ h1 < lr",error.message)
        }
    }
    @Test fun `intersection keeps distinct calculated parameters for both curves`() {
        val result=DiskCalculator().calculate(request)
        assertTrue(result.intersections.isNotEmpty())
        result.intersections.forEach { hit ->
            assertTrue(hit.refined)
            val first=assertNotNull(hit.first)
            val second=assertNotNull(hit.second)
            assertEquals(hit.x,first.a0,1e-8)
            assertEquals(hit.x,second.a0,1e-8)
            assertEquals(hit.y,first.omega,1e-8)
            assertEquals(hit.y,second.omega,1e-8)
            assertTrue(kotlin.math.abs(first.sigma-second.sigma) > .1)
        }
    }
    @Test fun `nonlinear crossing is refined using independent curve parameters`() {
        val expected=(kotlin.math.sqrt(21.0)-1)/2
        val hit=assertNotNull(refineIntersection(1.75,.75,0.0..3.0,
            { s -> CurvePoint(s,s*s,s) }, { s -> CurvePoint(s+1,4-s,s) }))
        assertTrue(hit.refined)
        assertEquals(expected,assertNotNull(hit.first).sigma,1e-9)
        assertEquals(expected-1,assertNotNull(hit.second).sigma,1e-9)
        assertEquals(expected,hit.x,1e-9)
        assertEquals(expected*expected,hit.y,1e-9)
    }
    @Test fun `solid disk uses the specified mass and transverse inertia`() {
        val r = DiskCalculator().calculate(request)
        assertEquals(46.875, r.mass, 1e-12)
        assertEquals(1.083984375, r.inertia, 1e-12)
        assertEquals(5, r.modes.size)
        assertEquals(5, r.curves.size)
        assertTrue(r.curves.all { it.size == 2024 })
        r.modes.forEach { mode ->
            assertEquals(0.0, mode.points.first().y, 1e-8)
            assertEquals(0.0, mode.points.last().y, 1e-4)
        }
    }

    @Test fun `dimensional geometry is normalized by shaft length`() {
        val calculator = DiskCalculator()
        val p = request.parameters
        val unit = calculator.calculate(request)
        val scaledRequest = request.copy(parameters = p.copy(
            lr = 4.0, d = p.d * 4, d0 = p.d0 * 4,
            h1 = p.h1 * 4, h0 = p.h0 * 4, l1 = p.l1 * 4,
            diskDiameter = p.diskDiameter * 4, diskInnerDiameter = p.diskInnerDiameter * 4,
        ))
        val scaled = calculator.calculate(scaledRequest)
        assertEquals(scaledRequest, scaled.request)
        assertEquals(unit.mass, scaled.mass)
        assertEquals(unit.inertia, scaled.inertia)
        assertEquals(unit.curves, scaled.curves)
        unit.modes.zip(scaled.modes).forEach { (u, v) ->
            assertEquals(u, v.copy(betaR = v.betaR * 4))
        }
    }

    @Test fun `lower branch is calculated rather than interpolated`() {
        val r=DiskCalculator().calculate(request)
        val c=r.curves[1]
        val actual=c.first { kotlin.math.abs(it.sigma-.00625)<1e-12 }
        val first=c.first(); val coarse=c.first { kotlin.math.abs(it.sigma-.05)<1e-12 }
        val interpolated=first.a0+(coarse.a0-first.a0)*(.00625/.05)
        assertTrue(kotlin.math.abs(actual.a0-interpolated)>.1)
        assertTrue(c.count { it.sigma>0 && it.sigma<.05 }>=1023)
    }
    @Test fun `shaft bore affects the calculation while sketch dimensions do not`() {
        val calculator=DiskCalculator()
        val original=calculator.calculate(request)
        val changed=calculator.calculate(request.copy(parameters=request.parameters.copy(d0=.02)))
        val sketch = calculator.calculate(request.copy(parameters=request.parameters.copy(h0=.15,diskInnerDiameter=.35)))
        assertEquals(original, sketch.copy(request = request))
        assertNotEquals(original.mass,changed.mass)
        assertNotEquals(original.modes.first().beta,changed.modes.first().beta)
    }
    @Test fun `invalid inputs fail before computation`() {
        val c=DiskCalculator()
        for (length in listOf(0.0, -1.0, Double.NaN, Double.POSITIVE_INFINITY)) {
            assertFailsWith<IllegalArgumentException> { c.calculate(request.copy(parameters=request.parameters.copy(lr=length))) }
        }
        assertFailsWith<IllegalArgumentException> { c.calculate(request.copy(parameters=request.parameters.copy(l1=1.0))) }
        assertFailsWith<IllegalArgumentException> { c.calculate(request.copy(parameters=request.parameters.copy(d0=.05))) }
        assertFailsWith<IllegalArgumentException> { c.calculate(request.copy(settings=Settings(2.0,1.0))) }
    }
}
