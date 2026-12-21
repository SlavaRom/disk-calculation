# DiskLab для GitHub Pages

Эта сборка запускает существующий Kotlin-модуль в браузере через Web Worker.
Она поддерживает обычный расчёт и уточнение D-разбиения, интерактивные графики,
сравнение двух последних результатов и экспорт PDF, CSV и PNG. PNG можно скачать
через значок камеры на графике. История хранится в браузере.
Серверные сохранения и постоянные ссылки в этой версии недоступны.

## Сборка и локальная проверка

Понадобятся JDK 21 и Node.js 24. Из корня проекта:

```sh
bash ./gradlew -p pages compileProductionExecutableKotlinJs
node pages/prepare-web.mjs
node pages/check-calculator.mjs
npm ci --prefix pages/build/web
npm run build --prefix pages/build/web
npm run preview --prefix pages/build/web
```

Файлы для публикации находятся в `pages/build/web/dist/`.
Скрипт подготовки собирает рабочую копию интерфейса в `pages/build/web/`.
Исходный интерфейс и конфигурация серверной версии в сборке не редактируются.

## Публикация

На GitHub Free можно использовать публичный репозиторий. Если исходный
репозиторий должен оставаться закрытым, можно опубликовать только содержимое
`pages/build/web/dist/` из отдельного публичного репозитория, выбрав
**Settings → Pages → Deploy from a branch**.

Для публикации из репозитория с исходниками добавьте новые файлы из `pages/`
и `.github/workflows/disklab-pages.yml` в основную ветку проекта:

1. В **Settings → Pages → Source** выберите **GitHub Actions**.
2. Откройте **Actions → Publish DiskLab to GitHub Pages → Run workflow** и выберите основную ветку.
3. После завершения откройте ссылку из шага публикации. Обычно адрес проекта
   имеет вид `https://<владелец>.github.io/<репозиторий>/`.

Workflow запускается вручную и загружает на Pages только готовую сборку.
