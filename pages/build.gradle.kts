plugins {
    kotlin("multiplatform") version "2.4.21"
}

repositories {
    mavenCentral()
}

kotlin {
    js {
        nodejs()
        useEsModules()
        binaries.executable()
    }
    sourceSets.jsMain {
        kotlin.srcDir("../math-core/src/main/kotlin")
    }
}
