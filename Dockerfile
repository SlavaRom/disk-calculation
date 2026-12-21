# syntax=docker/dockerfile:1
FROM eclipse-temurin:21-jdk AS build
WORKDIR /workspace
COPY --chmod=0755 gradlew ./
COPY settings.gradle.kts build.gradle.kts ./
COPY gradle gradle
# Warm the wrapper independently of sources; keep distributions, dependencies
# and Gradle task outputs across invalidated Docker layers.
RUN --mount=type=cache,id=diploma-gradle,target=/root/.gradle,sharing=locked \
    ./gradlew --version --no-daemon
COPY math-core/build.gradle.kts math-core/build.gradle.kts
COPY math-core/src/main math-core/src/main
COPY src/main src/main
RUN --mount=type=cache,id=diploma-gradle,target=/root/.gradle,sharing=locked \
    ./gradlew bootJar --no-daemon --build-cache
FROM eclipse-temurin:21-jre
WORKDIR /app
RUN useradd --system --uid 10001 app
COPY --from=build /workspace/build/libs/diploma-0.0.1-SNAPSHOT.jar app.jar
USER app
EXPOSE 8080
ENTRYPOINT ["java","-XX:MaxRAMPercentage=75","-jar","app.jar"]
