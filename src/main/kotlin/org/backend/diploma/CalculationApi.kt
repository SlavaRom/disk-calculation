package org.backend.diploma

import io.minio.*
import org.backend.diploma.math.*
import org.slf4j.LoggerFactory
import org.springframework.beans.factory.annotation.Value
import org.springframework.http.*
import org.springframework.http.converter.HttpMessageNotReadableException
import org.springframework.jdbc.core.JdbcTemplate
import org.springframework.stereotype.Service
import org.springframework.web.bind.annotation.*
import org.springframework.web.server.ResponseStatusException
import org.springframework.web.method.annotation.MethodArgumentTypeMismatchException
import tools.jackson.databind.json.JsonMapper
import java.io.ByteArrayInputStream
import java.util.Base64
import java.util.UUID
import java.util.concurrent.Semaphore

@Service
class CalculationService {
    private val slots=Semaphore(2)
    fun calculate(request: CalculationRequest): CalculationResult {
        if(!slots.tryAcquire()) throw ResponseStatusException(HttpStatus.TOO_MANY_REQUESTS,"Сервер выполняет другие расчёты. Повторите позже.")
        try { return DiskCalculator().calculate(request) } finally { slots.release() }
    }
}

data class SaveRequest(val request: CalculationRequest, val eigenfunctionsPng: String, val regionsPng: String, val title: String?=null, val comment: String?=null)
data class SavedCalculation(val id: UUID, val title: String?, val comment: String?, val createdAt: String, val result: CalculationResult)
data class SavedLink(val id: UUID, val path: String)

@Service
class CalculationStorage(
    private val jdbc: JdbcTemplate,
    private val json: JsonMapper,
    @Value("\${storage.endpoint}") endpoint: String,
    @Value("\${storage.access-key}") accessKey: String,
    @Value("\${storage.secret-key}") secretKey: String,
    @Value("\${storage.bucket}") private val bucket: String
) {
    private val client=MinioClient.builder().endpoint(endpoint).credentials(accessKey,secretKey).build()
    private val log=LoggerFactory.getLogger(javaClass)
    private val signature=byteArrayOf(-119,80,78,71,13,10,26,10)
    private fun png(value: String): ByteArray {
        require(value.startsWith("data:image/png;base64,")) { "Графики должны быть в PNG" }
        require(value.length<=8_000_000) { "Изображение слишком большое" }
        val bytes=Base64.getDecoder().decode(value.substringAfter(','))
        require(bytes.size>=24 && bytes.take(8).toByteArray().contentEquals(signature)) { "Некорректный PNG" }
        return bytes
    }
    @Synchronized private fun ensureBucket() {
        if(!client.bucketExists(BucketExistsArgs.builder().bucket(bucket).build()))
            client.makeBucket(MakeBucketArgs.builder().bucket(bucket).build())
    }
    fun save(input: SaveRequest,result: CalculationResult): SavedLink {
        require((input.title?.length ?: 0)<=200) { "Название: не более 200 символов" }
        require((input.comment?.length ?: 0)<=5000) { "Комментарий: не более 5000 символов" }
        val images=mapOf("eigenfunctions" to png(input.eigenfunctionsPng),"regions" to png(input.regionsPng))
        val id=UUID.randomUUID(); val uploaded=mutableListOf<String>()
        ensureBucket()
        try {
            for((name,bytes) in images) {
                val key="$id/$name.png"
                client.putObject(PutObjectArgs.builder().bucket(bucket).`object`(key)
                    .stream(ByteArrayInputStream(bytes),bytes.size.toLong(),-1).contentType("image/png").build())
                uploaded.add(key)
            }
            jdbc.update("INSERT INTO calculations(id,title,comment,result) VALUES (?,?,?,CAST(? AS jsonb))",
                id,input.title?.trim()?.takeIf { it.isNotEmpty() },input.comment?.trim()?.takeIf { it.isNotEmpty() },json.writeValueAsString(result))
        } catch(e: Exception) {
            uploaded.forEach { key -> runCatching { client.removeObject(RemoveObjectArgs.builder().bucket(bucket).`object`(key).build()) }.onFailure { log.warn("Failed to clean up object {}",key,it) } }
            throw e
        }
        return SavedLink(id,"/calculations/$id")
    }
    fun get(id: UUID): SavedCalculation = jdbc.query("SELECT id,title,comment,created_at,result::text AS result FROM calculations WHERE id=?",
        { rs,_ -> SavedCalculation(id,rs.getString("title"),rs.getString("comment"),rs.getTimestamp("created_at").toInstant().toString(),json.readValue(rs.getString("result"),CalculationResult::class.java)) },id)
        .firstOrNull() ?: throw ResponseStatusException(HttpStatus.NOT_FOUND,"Расчёт не найден")
    fun image(id: UUID,name: String): ByteArray {
        require(name in setOf("eigenfunctions","regions")) { "Неизвестный график" }
        get(id)
        return client.getObject(GetObjectArgs.builder().bucket(bucket).`object`("$id/$name.png").build()).use { it.readBytes() }
    }
}

@RestController
@RequestMapping("/api")
class CalculationApi(private val service: CalculationService,private val storage: CalculationStorage) {
    @GetMapping("/health") fun health()=mapOf("status" to "ok")
    @PostMapping("/calculate") fun calculate(@RequestBody input: CalculationRequest)=service.calculate(input)
    @PostMapping("/calculations")
    @ResponseStatus(HttpStatus.CREATED)
    fun save(@RequestBody input: SaveRequest)=storage.save(input,service.calculate(input.request))
    @GetMapping("/calculations/{id}") fun get(@PathVariable id: UUID)=storage.get(id)
    @GetMapping("/calculations/{id}/images/{name}",produces=[MediaType.IMAGE_PNG_VALUE])
    fun image(@PathVariable id: UUID,@PathVariable name: String): ResponseEntity<ByteArray> = ResponseEntity.ok()
        .cacheControl(CacheControl.maxAge(java.time.Duration.ofDays(365)).cachePublic().immutable())
        .body(storage.image(id,name))
}

@RestControllerAdvice
class ApiErrors {
    private val log=LoggerFactory.getLogger(javaClass)
    @ExceptionHandler(HttpMessageNotReadableException::class, MethodArgumentTypeMismatchException::class)
    fun malformed()=ResponseEntity.badRequest().body(mapOf("message" to "Некорректный запрос: проверьте числовые параметры и идентификатор расчёта"))
    @ExceptionHandler(IllegalArgumentException::class)
    fun invalid(e: IllegalArgumentException)=ResponseEntity.badRequest().body(mapOf("message" to (e.message ?: "Некорректные параметры")))
    @ExceptionHandler(RootSearchException::class)
    fun rootSearch(e: RootSearchException)=ResponseEntity.badRequest().body(mapOf("message" to e.message, "determinant" to e.determinant))
    @ExceptionHandler(ResponseStatusException::class)
    fun status(e: ResponseStatusException)=ResponseEntity.status(e.statusCode).body(mapOf("message" to e.reason))
    @ExceptionHandler(Exception::class)
    fun failed(e: Exception): ResponseEntity<Map<String,String>> {
        log.error("API operation failed",e)
        return ResponseEntity.internalServerError().body(mapOf("message" to "Не удалось выполнить операцию. Проверьте доступность хранилищ и повторите попытку."))
    }
}
