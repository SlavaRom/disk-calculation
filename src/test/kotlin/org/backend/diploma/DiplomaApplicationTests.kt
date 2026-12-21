package org.backend.diploma

import org.backend.diploma.math.*
import org.junit.jupiter.api.Test
import kotlin.test.assertEquals

class DiplomaApplicationTests {
    @Test fun `API service delegates to math module`() {
        val result=CalculationService().calculate(CalculationRequest(Parameters(.2,.12,1.2,.8,1.0,2.0,1.6,.71,.1,.1,.9,.05,.1,lr=4.0),Settings(0.0,1.0)))
        assertEquals(5,result.modes.size)
        assertEquals("solid-disk-v4-dimensional-length",result.modelVersion)
        assertEquals(46.875, result.mass, 1e-12)
        val first = result.modes.first()
        assertEquals(first.beta / 4, first.betaR)
    }
}
