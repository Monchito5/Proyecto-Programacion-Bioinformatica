## 1. Principio general

Una estructura profesional debería separar tres cosas:

1. **Código fuente** → `src/`
2. **Pruebas** → `tests/`
3. **Documentación y configuración** → raíz del proyecto y `docs/`

Por ejemplo:

```text
mi-proyecto/
├── .github/
│   ├── workflows/
│   ├── ISSUE_TEMPLATE/
│   └── PULL_REQUEST_TEMPLATE.md
│
├── docs/
│   └── architecture/
│
├── src/
│   ├── ...
│
├── tests/
│   ├── unit/
│   └── integration/
│
├── scripts/
│
├── config/
│
├── .gitignore
├── .gitattributes
├── CONTRIBUTING.md
├── LICENSE
├── README.md
├── CHANGELOG.md
└── [archivo de configuración del proyecto]
```

No es necesario crear **todas** estas carpetas si todavía no tienen utilidad. La idea es crear una base preparada para crecer, evitando una estructura artificial.

---

# 2. ¿Cómo debería ser el primer commit?

El primer commit **no debería contener toda la aplicación**.

Para un proyecto grande, recomiendo que el primer commit establezca únicamente la infraestructura inicial:

```text
README.md
.gitignore
.gitattributes
LICENSE
CONTRIBUTING.md
CHANGELOG.md
src/
tests/
docs/
.github/
```

El objetivo es que después de:

```bash
git clone <repositorio>
```

otra persona pueda entender inmediatamente:

* qué es el proyecto;
* cómo está organizado;
* qué tecnologías utiliza;
* cómo contribuir;
* qué archivos no deben entrar al repositorio;
* bajo qué licencia está;
* cómo se ejecutarán posteriormente las pruebas y CI/CD.

GitHub recomienda específicamente utilizar un `README` para facilitar la comprensión y navegación del repositorio. ([GitHub Docs][1])

---

# 3. Un primer commit profesional

Un ejemplo adecuado sería:

```bash
git init
git branch -M main

git add .
git commit -m "chore: initialize project structure"

git remote add origin <URL_DEL_REPOSITORIO>
git push -u origin main
```

El mensaje:

```text
chore: initialize project structure
```

es preferible a algo como:

```text
first commit
```

porque describe **qué contiene realmente el commit**.

GitHub no obliga a utilizar Conventional Commits, pero es una convención muy útil para proyectos grandes. La especificación define el formato:

```text
<type>[optional scope]: <description>
```

y establece, entre otros, `feat` para nuevas funcionalidades y `fix` para correcciones. ([GitHub][2])

---

# 4. Convención de commits recomendada

Para un proyecto grande utilizaría:

| Tipo       | Uso                                         |
| ---------- | ------------------------------------------- |
| `feat`     | Nueva funcionalidad                         |
| `fix`      | Corrección de errores                       |
| `docs`     | Documentación                               |
| `refactor` | Reestructuración sin cambiar comportamiento |
| `test`     | Pruebas                                     |
| `build`    | Sistema de compilación/dependencias         |
| `ci`       | Integración y automatización                |
| `perf`     | Mejoras de rendimiento                      |
| `style`    | Formato/estilo sin cambio funcional         |
| `chore`    | Mantenimiento general                       |

Ejemplos:

```text
chore: initialize project structure
docs: add project architecture documentation
feat(auth): add user authentication
feat(users): add user registration
fix(auth): validate expired sessions
test(users): add registration tests
refactor(database): separate repository layer
ci: add automated test workflow
```

Una ventaja importante es que el historial deja de ser simplemente:

```text
update
changes
final
fix
more changes
final final
```

y se convierte en información utilizable tanto por humanos como por herramientas. Conventional Commits está diseñado precisamente para hacer explícito el significado de cada commit. ([GitHub][2])

---

# 5. Los commits deben ser pequeños y lógicos

En proyectos grandes evitaría esto:

```text
feat: add entire application
```

con 80 archivos modificados.

Es mejor dividir:

```text
chore: initialize project structure
docs: add project requirements
feat(database): add database configuration
feat(auth): add authentication module
feat(users): add user entity
test(users): add user tests
```

Cada commit debería representar una modificación lógica que pueda revisarse y, cuando sea razonable, revertirse de manera independiente.

Esto también facilita los Pull Requests y las revisiones de código.

---

# 6. Ramas

Para un proyecto grande no recomiendo trabajar directamente sobre `main`.

Una estructura sencilla puede ser:

```text
main
│
├── feature/user-authentication
├── feature/user-management
├── feature/payment-system
├── fix/login-validation
└── refactor/database-layer
```

GitHub recomienda utilizar ramas para aislar el trabajo antes de incorporarlo a la rama principal. ([GitHub][3])

Por ejemplo:

```bash
git checkout -b feature/user-authentication
```

Después:

```text
feature/user-authentication
        │
        ├── commits
        ├── commits
        └── commits
              │
              ▼
        Pull Request
              │
              ▼
             main
```

---

# 7. `main` debe ser una rama protegida

En un proyecto grande, `main` debería representar una versión que cumple determinados criterios de calidad.

GitHub permite proteger ramas mediante reglas que pueden exigir:

* Pull Request;
* revisiones;
* pruebas automáticas;
* resolución de conversaciones;
* commits firmados;
* historial lineal;
* aprobación de Code Owners;
* despliegues exitosos.

([GitHub Docs][4])

Una configuración razonable sería:

```text
main
 │
 ├── ❌ push directo
 │
 ├── ❌ force push
 │
 ├── ✅ Pull Request
 │
 ├── ✅ CI
 │
 ├── ✅ revisión
 │
 └── ✅ merge
```

Esto adquiere mucha importancia cuando participan varios desarrolladores.

---

# 8. Pull Requests

El flujo recomendado sería:

```text
Issue
  ↓
Branch
  ↓
Development
  ↓
Commit(s)
  ↓
Push
  ↓
Pull Request
  ↓
CI / Tests
  ↓
Code Review
  ↓
Merge
  ↓
main
```

GitHub permite utilizar plantillas de Pull Request para obligar a proporcionar información relevante, como propósito del cambio, pruebas realizadas, issues relacionadas y checklist. ([GitHub Docs][5])

Por ejemplo:

```text
.github/
└── PULL_REQUEST_TEMPLATE.md
```

con:

```markdown
## Descripción

<!-- Describe qué cambia este PR -->

## Issue relacionada

Closes #

## Cambios realizados

- [ ] ...
- [ ] ...
- [ ] ...

## Pruebas

- [ ] Pruebas unitarias
- [ ] Pruebas de integración
- [ ] Pruebas manuales

## Checklist

- [ ] El código compila
- [ ] Las pruebas pasan
- [ ] La documentación fue actualizada
- [ ] No se incluyeron secretos
```

---

# 9. `.gitignore` desde el primer commit

Este archivo debería existir **antes de comenzar a desarrollar seriamente**.

Nunca deberían terminar en Git:

```text
.env
.env.local
node_modules/
dist/
build/
bin/
obj/
.vscode/
.idea/
*.log
*.tmp
```

La lista exacta depende del lenguaje.

Por ejemplo, para un proyecto Java:

```text
target/
*.class
.idea/
.vscode/
*.iml
.env
```

Para Node.js:

```text
node_modules/
dist/
.env
.env.*
```

La regla fundamental es:

> **El repositorio contiene el código y los archivos necesarios para reproducir el proyecto, no los archivos generados localmente.**

---

# 10. Nunca subir secretos

Especialmente en proyectos grandes:

```text
API_KEY=...
DATABASE_PASSWORD=...
JWT_SECRET=...
AWS_SECRET_ACCESS_KEY=...
```

no deben aparecer en el repositorio.

En su lugar:

```text
.env.example
```

puede contener:

```env
DATABASE_URL=
DATABASE_USER=
DATABASE_PASSWORD=
API_KEY=
```

pero sin valores reales.

---

# 11. `CONTRIBUTING.md`

Cuando el proyecto empieza a crecer, conviene documentar cómo contribuir:

```text
CONTRIBUTING.md
```

Por ejemplo:

```markdown
# Contribución

## Ramas

Las nuevas funcionalidades deben utilizar:

feature/<nombre>

Las correcciones deben utilizar:

fix/<nombre>

## Commits

Utilizamos Conventional Commits.

Ejemplo:

feat(auth): add login validation

## Pull Requests

Todo cambio debe realizarse mediante Pull Request.

## Pruebas

Los cambios deben incluir las pruebas correspondientes.
```

Esto evita que cada desarrollador invente sus propias reglas.

---

# 12. `CODEOWNERS`

En proyectos grandes resulta especialmente útil:

```text
.github/
└── CODEOWNERS
```

Por ejemplo:

```text
/src/auth/       @equipo-seguridad
/src/database/   @equipo-backend
/docs/           @equipo-documentacion
```

GitHub puede utilizar `CODEOWNERS` para solicitar automáticamente revisiones de las personas o equipos responsables de determinadas partes del código. ([GitHub Docs][5])

---

# 13. GitHub Actions desde el inicio

Una estructura profesional puede incluir:

```text
.github/
└── workflows/
    ├── tests.yml
    ├── build.yml
    └── lint.yml
```

Por ejemplo:

```text
Push / Pull Request
        ↓
GitHub Actions
        ↓
┌───────────────┐
│ Build         │
│ Tests         │
│ Lint          │
│ Security      │
└───────┬───────┘
        ↓
     PASS/FAIL
```

GitHub señala que Actions puede ejecutar compilación y pruebas automáticamente en los Pull Requests, mientras que herramientas como Code Scanning y Dependabot ayudan a detectar problemas de seguridad y dependencias vulnerables. ([GitHub Docs][6])

---

# 14. Estructura que recomiendo para comenzar

Si estás iniciando **un proyecto grande de software desde cero**, yo utilizaría inicialmente:

```text
project-name/
│
├── .github/
│   ├── workflows/
│   │   └── ci.yml
│   ├── ISSUE_TEMPLATE/
│   ├── PULL_REQUEST_TEMPLATE.md
│   └── CODEOWNERS
│
├── docs/
│   ├── architecture/
│   ├── requirements/
│   └── api/
│
├── src/
│
├── tests/
│   ├── unit/
│   └── integration/
│
├── scripts/
│
├── .gitignore
├── .gitattributes
├── .editorconfig
├── CONTRIBUTING.md
├── CHANGELOG.md
├── LICENSE
├── README.md
└── [configuración del proyecto]
```

Sin embargo, **no crearía carpetas vacías solamente por cumplir una estructura**. Por ejemplo, si todavía no existe una arquitectura documentada, `docs/architecture/` puede incorporarse posteriormente.

---

# 15. Secuencia de primeros commits

Para un proyecto grande, una secuencia bastante limpia sería:

### Commit 1 — infraestructura

```text
chore: initialize project structure
```

Incluye:

```text
README.md
.gitignore
.gitattributes
.editorconfig
LICENSE
CONTRIBUTING.md
src/
tests/
docs/
.github/
```

### Commit 2 — documentación inicial

```text
docs: add project requirements
```

### Commit 3 — arquitectura

```text
docs: add system architecture
```

### Commit 4 — configuración

```text
build: configure project dependencies
```

### Commit 5 — CI

```text
ci: add continuous integration workflow
```

### Commit 6 — primera funcionalidad

```text
feat: add initial application module
```

Esto produce un historial mucho más comprensible que introducir toda la estructura, código, documentación y configuración en un único commit.

---

## 16. Convenciones que establecería desde el día 1

| Elemento                | Convención recomendada             |
| ----------------------- | ---------------------------------- |
| Rama principal          | `main`                             |
| Features                | `feature/nombre`                   |
| Bugs                    | `fix/nombre`                       |
| Refactorización         | `refactor/nombre`                  |
| Documentación           | `docs/nombre`                      |
| CI/CD                   | `ci/nombre`                        |
| Commits                 | Conventional Commits               |
| PR                      | Obligatorio para `main`            |
| Tests                   | Obligatorios antes de merge        |
| Secretos                | Nunca en Git                       |
| Dependencias            | Archivo del gestor correspondiente |
| Documentación           | `README.md` + `docs/`              |
| Responsables            | `CODEOWNERS`                       |
| Automatización          | `.github/workflows/`               |
| Historial               | Commits pequeños y coherentes      |
| Cambios no relacionados | Separarlos                         |

---

## Conclusión

Para un proyecto grande, el **primer commit ideal no es "la primera versión del programa"**, sino el establecimiento de las reglas y el esqueleto sobre el que crecerá el proyecto:

```text
                    REPOSITORIO
                         │
          ┌──────────────┼──────────────┐
          ▼              ▼              ▼
      Estructura     Convenciones    Seguridad
          │              │              │
       src/tests      commits/PR      .gitignore
       docs/.github    branches       secretos
          │              │              │
          └──────────────┼──────────────┘
                         ▼
                       main
```

Para un proyecto académico que posteriormente pueda evolucionar a un proyecto profesional, **sí recomiendo adoptar estas convenciones desde el primer commit**, especialmente `README`, `.gitignore`, estructura `src/tests/docs`, Conventional Commits, ramas por funcionalidad y Pull Requests. GitHub proporciona mecanismos específicos para estandarizar PR, Code Owners, ramas protegidas y automatización, por lo que estas prácticas escalan bien cuando aumenta el número de desarrolladores. ([GitHub Docs][5])
