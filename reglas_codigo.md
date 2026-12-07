# Convenciones de Código
## IDE ESP32-S31 - Módulo Herramientas

**Equipo**: GRIS  
**Versión**: 1.0  
**Lenguaje Principal**: Python 3.11+  
**Fecha de Aprobación**: 11 de septiembre de 2026

---

## 📖 Tabla de Contenidos

1. [Encabezados de Archivo](#encabezados-de-archivo)
2. [Nomenclatura de Identificadores](#nomenclatura-de-identificadores)
3. [Constantes Simbólicas](#constantes-simbólicas)
4. [Funciones y Métodos](#funciones-y-métodos)
5. [Documentación](#documentación)
6. [Estructura de Código](#estructura-de-código)
7. [Ejemplos Prácticos](#ejemplos-prácticos)
8. [Herramientas Automatizadas](#herramientas-automatizadas)

---

## 1️⃣ Encabezados de Archivo

### Archivo Principal (main.py)

**Obligatorio para**:
- Punto de entrada de la aplicación (`src/main.py`)
- Módulos principales (`src/ui/principal.py`, `src/logica/gestorPlaca.py`, etc.)
- Solo el archivo principal contiene descripción completa

```python
#!/usr/bin/env python3
# Archivo: main.py
# Proyecto: IDE ESP32-S31 - Módulo Herramientas
# Equipo: GRIS
# Versión: 1.0
# Descripción: Punto de entrada principal de la aplicación.

"""
Módulo: Descripción breve de propósito y funcionalidades.

Características:
- Característica 1
- Característica 2

Dependencias:
- flet
- pyserial
"""

import sys
from pathlib import Path

# ... resto del código
```

### Archivos Secundarios

**Encabezado reducido**:

```python
# Archivo: gestorPlaca.py
# Proyecto: IDE ESP32-S31 - Módulo Herramientas
# Equipo: GRIS

"""Gestión de placas ESP32-S31 conectadas al sistema."""

import sys
from typing import List, Optional

# ... resto del código
```

---

## 2️⃣ Nomenclatura de Identificadores

### Variables

**Convención**: `camelCase` (comienza en minúscula)  
**Regla**: Cada palabra ≥ 3 caracteres (excepto i, j, k para iteración)

✅ **Correcto**:
```python
totalComputadoras = 0
velocidadDefecto = 115200
puertosDisponibles = []
textoFormateo = "Texto"
contadorIntentosConexion = 3
```

❌ **Incorrecto**:
```python
total_computadoras = 0  # snake_case (en Python sería aceptable, pero NO)
vel = 115200  # Abreviatura < 3 caracteres
pd = []  # Abreviatura confusa
t = "Texto"  # Letra individual
contador = 3  # No expresa bien qué cuenta
```

### Constantes Simbólicas

**Convención**: `UPPER_SNAKE_CASE`  
**Ubicación**: Archivo `constantes.py` o inicio del archivo

✅ **Correcto**:
```python
# src/config/constantes.py
MAX_INTENTOS_CONEXION = 3
VELOCIDAD_PUERTO_DEFECTO = 115200
TIMEOUT_PUERTO_SEGUNDOS = 5
RUTAS_ARCHIVO_CONFIG = ["config.yaml", ".config/app.yaml"]
```

❌ **Incorrecto**:
```python
maxIntentosConexion = 3  # Debería ser constante
velocidad_puerto_defecto = 115200  # snake_case sin ser constante
VELOCIDAD = 115200  # Muy genérico
```

### Arreglos/Colecciones

**Convención**: Plural **solo si representa colección**

✅ **Correcto**:
```python
puertos = ["/dev/ttyUSB0", "COM3"]  # Colección
placas = {"esp32s3": {}, "esp32c3": {}}  # Colección
nombreArchivo = "config.yaml"  # Singular, un valor
```

❌ **Incorrecto**:
```python
puerto = ["/dev/ttyUSB0", "COM3"]  # Singular pero es colección
placa = {"esp32s3": {}}  # Singular pero es colección
archivos = "config.yaml"  # Plural pero es un valor
```

### Funciones y Métodos

**Convención**: `camelCase` con forma `verboComplemento`  
**Regla**: Verbo claro que describe la acción

✅ **Correcto**:
```python
def crearVentanaPrincipal() -> Window:
    """Crear y retornar ventana principal."""
    
def validarPuerto(puerto: str) -> bool:
    """Validar si puerto tiene formato correcto."""
    
def calcularTamanioArchivo(ruta: str) -> int:
    """Calcular tamaño en bytes del archivo."""
    
def mostrarNotificacion(mensaje: str, tipo: str) -> None:
    """Mostrar notificación al usuario."""
```

❌ **Incorrecto**:
```python
def ventanaPrincipal():  # Nombre, no verbo
    
def puerto_valido(puerto):  # snake_case y verbo implícito
    
def tamano(ruta):  # Muy genérico
    
def notif(msg, t):  # Abreviaturas
```

### Clases

**Convención**: `PascalCase` (CapWords)  
**Regla**: Sustantivo que describe la clase

✅ **Correcto**:
```python
class GestorPlaca:
    """Gestionar placas ESP32-S31."""
    
class MonitorSerie:
    """Monitor de puerto serie."""
    
class DialogoSeleccionPuerto:
    """Diálogo para seleccionar puerto."""
    
class ComunicacionSerieAsync:
    """Comunicación asincrónica por puerto serie."""
```

❌ **Incorrecto**:
```python
class gestorPlaca:  # camelCase en clase
    
class monitorSerie:  # camelCase en clase
    
class DlgPort:  # Abreviatura
    
class com_serie:  # snake_case en clase
```

---

## 3️⃣ Constantes Simbólicas

### Ubicación y Organización

```python
# En src/config/constantes.py (archivo centralizado)
# Organizado por categoría, en orden alfabético dentro de cada grupo

# Información de la Aplicación
EMPRESA = "Equipo GRIS"
NOMBRE_APP = "IDE ESP32-S31"
VERSION_APP = "1.0.0"

# Configuración de Puertos
PUERTO_DEFECTO_WINDOWS = "COM3"
PUERTO_DEFECTO_UNIX = "/dev/ttyUSB0"
VELOCIDAD_DEFECTO = 115200
VELOCIDADES_PERMITIDAS = [9600, 19200, 38400, 57600, 115200, 230400, 460800]
TIMEOUT_PUERTO_SEGUNDOS = 5

# Códigos de Error
ERROR_PUERTO_NO_DISPONIBLE = 101
ERROR_PLACA_NO_DETECTADA = 102
ERROR_ARDUINO_CLI_FALLO = 103

# Rutas (usar pathlib.Path en tiempo de ejecución)
RUTA_CONFIGURACION = "config.yaml"
RUTA_LOG = "logs/aplicacion.log"
```

### Uso en Código

```python
from config.constantes import (
    VELOCIDAD_DEFECTO,
    TIMEOUT_PUERTO_SEGUNDOS,
    ERROR_PUERTO_NO_DISPONIBLE,
)

# ✅ Correcto: usar constante
puerto_serie.open(baudrate=VELOCIDAD_DEFECTO)

# ❌ Incorrecto: número mágico
puerto_serie.open(baudrate=115200)
```

### Excepción: Literales Permitidos

```python
# ✅ Permitido: índices de iteración
for i in range(10):
    procesar(datos[i])

# ✅ Permitido: sentinelas obvias sin significado
resultado = valor if valor != 0 else defecto

# ✅ Permitido: strings de configuración conocidos
archivo_config = "config.yaml"  # Si no es reutilizable
```

---

## 4️⃣ Funciones y Métodos

### Longitud Máxima

- **Línea**: Máximo **100 caracteres**
- **Función**: Máximo **50 líneas** (desde `def` hasta `return`)

**Violación de límite = Refactorizar en funciones más pequeñas**

```python
# ✅ Correcto: función < 50 líneas, clara
def conectarPuerto(puerto: str, velocidad: int = 115200) -> bool:
    """Conectar a puerto serie."""
    try:
        ser = serial.Serial(puerto, velocidad, timeout=TIMEOUT_PUERTO)
        ser.close()  # Probar solo
        return True
    except serial.SerialException as exc:
        logging.error(f"Error conectar {puerto}: {exc}")
        return False

# ❌ Incorrecto: función monolítica > 50 líneas
def conectarYLeerPuerto(puerto, velocidad):
    # 20 líneas de inicialización
    # 15 líneas de lectura
    # 20 líneas de procesamiento
    # 10 líneas de error handling
    # = 65 líneas total
    pass
```

### Documentación con Docstring

**Formato**: Google-style (compatible con Sphinx)

```python
def calcularTamanioArchivo(ruta: str) -> int:
    """Calcular el tamaño total en bytes de un archivo.
    
    Abre el archivo, lee su contenido y retorna la cantidad de bytes.
    Maneja excepciones de archivo no encontrado.
    
    Args:
        ruta: Ruta absoluta o relativa al archivo.
    
    Returns:
        Tamaño en bytes, o -1 si hay error.
    
    Raises:
        FileNotFoundError: Si archivo no existe.
        PermissionError: Si no hay permiso de lectura.
    
    Ejemplos:
        >>> calcularTamanioArchivo("config.yaml")
        1024
    """
    if not Path(ruta).exists():
        raise FileNotFoundError(f"Archivo no existe: {ruta}")
    
    return Path(ruta).stat().st_size
```

### Parámetros y Retorno

```python
# ✅ Correcto: tipos explícitos
def leerPuerto(puerto: str, timeout: int = 5) -> bytes:
    """Leer datos del puerto serie."""
    
def procesarDatos(datos: bytes, filtro: Optional[str] = None) -> dict:
    """Procesar datos binarios."""
    
# ❌ Incorrecto: sin tipos
def leerPuerto(puerto, timeout):
    """Leer datos del puerto."""
    
def procesarDatos(datos, filtro):
    """Procesar datos."""
```

---

## 5️⃣ Documentación

### Comentarios en Español

**Obligatorio**: Ortografía impecable, puntuación correcta

```python
# ✅ Correcto: comentario bien escrito
# Esperar a que el puerto esté listo antes de leer.
tiempo.sleep(TIEMPO_ESPERA_PUERTO)

# ❌ Incorrecto: ortografía y puntuación deficientes
# esperar a que el puerto este listo antes de leer
tiempo.sleep(TIEMPO_ESPERA_PUERTO)
```

### Tipos de Comentarios Permitidos

1. **Justificación de código no obvio**:
```python
# Se usa threading porque la lectura serial es bloqueante
def leerSerieAsync():
    thread = threading.Thread(target=leerSerie)
    thread.start()
```

2. **Advertencias importantes**:
```python
# IMPORTANTE: Este puerto debe estar disponible en todas las plataformas
PUERTO_LOG = "/tmp/app.log"  # En Windows, crear directorio si falta
```

3. **TODO y FIXME**:
```python
# TODO: Implementar reconexión automática después de Sprint 3
# FIXME: Bug en Linux: puerto USB se desconecta sin aviso
```

### Comentarios NO Permitidos

```python
# ❌ NO: Duplicar código
velocidad = 115200  # Establecer velocidad en 115200

# ❌ NO: Redacción de requisitos
# El usuario debe seleccionar una placa antes de flashear
# según el requisito RF-05

# ❌ NO: Código comentado
# puerto.open()
# puerto.close()
```

---

## 6️⃣ Estructura de Código

### Variables Locales

```python
# ✅ Correcto: declarar al inicio de función
def procesarDatos(datos: bytes) -> dict:
    """Procesar datos serie."""
    resultado = {}
    contador = 0
    esValido = True
    
    for byte in datos:
        if esValido:
            contador += 1
            resultado[contador] = byte
    
    return resultado
```

### Variables Globales

**Evitar excepto estado persistente**:

```python
# ✅ Permitido: Instancia singleton de configuración
config_app = None

def inicializar():
    global config_app
    config_app = Configuracion()

# ❌ NO permitido: Variables globales innecesarias
contador_global = 0  # Mejor como parámetro o atributo de clase

puerto_abierto = None  # Mejor encapsular en clase GestorPuerto
```

### Estructura de Clases

```python
class GestorPlaca:
    """Gestión de placas ESP32-S31."""
    
    # Atributos privados al inicio, documentados
    def __init__(self, config: Configuracion):
        """Inicializar gestor de placas."""
        self._configuracion = config
        self._placa_actual: Optional[str] = None
        self._informacion_placa: dict = {}
    
    # Métodos públicos
    def seleccionarPlaca(self, placa_id: str) -> bool:
        """Seleccionar placa actual."""
        if self._validarPlacaExiste(placa_id):
            self._placa_actual = placa_id
            return True
        return False
    
    # Métodos privados (prefijo _)
    def _validarPlacaExiste(self, placa_id: str) -> bool:
        """Validar si placa existe (privado)."""
        return placa_id in self._placa_actual
```

### Manejo de Excepciones

```python
# ✅ Correcto: Capturar, loguear, actuar
try:
    puerto.open()
except serial.SerialException as excepcion:
    logging.error(f"No se pudo abrir puerto: {excepcion}")
    mostrarNotificacion("Puerto no disponible", tipo="error")
    return False

# ❌ Incorrecto: Capturar sin actuar
try:
    puerto.open()
except:  # Nunca: except desnudo
    pass

# ❌ Incorrecto: Sin logging
try:
    puerto.open()
except serial.SerialException:
    return False  # ¿Por qué falló? No se sabe
```

---

## 7️⃣ Ejemplos Prácticos

### Ejemplo 1: Módulo de Comunicación Serial

```python
# Archivo: comunicacionSerie.py
# Proyecto: IDE ESP32-S31 - Módulo Herramientas
# Equipo: GRIS

"""Comunicación bidireccional por puerto serie."""

import logging
import threading
from typing import Callable, Optional
import serial

from config.constantes import VELOCIDAD_DEFECTO, TIMEOUT_PUERTO_SEGUNDOS
from utilidades.validadores import validarPuerto, validarVelocidad


class ComunicacionSerie:
    """Gestionar comunicación serial con la placa."""
    
    def __init__(self, puerto: str, velocidad: int = VELOCIDAD_DEFECTO):
        """Inicializar comunicación serie.
        
        Args:
            puerto: Identificador del puerto (ej: /dev/ttyUSB0, COM3)
            velocidad: Baudios (por defecto 115200)
        
        Raises:
            ValueError: Si puerto o velocidad son inválidos
        """
        if not validarPuerto(puerto):
            raise ValueError(f"Puerto inválido: {puerto}")
        if not validarVelocidad(velocidad):
            raise ValueError(f"Velocidad no soportada: {velocidad}")
        
        self._puerto = puerto
        self._velocidad = velocidad
        self._conexion: Optional[serial.Serial] = None
        self._leyendo = False
        self._callback_datos: Optional[Callable] = None
        self._logger = logging.getLogger(__name__)
    
    def conectar(self) -> bool:
        """Conectar al puerto serie.
        
        Returns:
            True si conexión exitosa, False en caso contrario
        """
        try:
            self._conexion = serial.Serial(
                self._puerto,
                self._velocidad,
                timeout=TIMEOUT_PUERTO_SEGUNDOS
            )
            self._logger.info(f"Conectado a {self._puerto}")
            return True
        except serial.SerialException as exc:
            self._logger.error(f"Error conectar {self._puerto}: {exc}")
            return False
    
    def desconectar(self) -> None:
        """Desconectar del puerto serie."""
        self._leyendo = False
        if self._conexion and self._conexion.is_open:
            self._conexion.close()
            self._logger.info(f"Desconectado de {self._puerto}")
    
    def escribir(self, datos: bytes) -> bool:
        """Escribir datos al puerto.
        
        Args:
            datos: Bytes a enviar
        
        Returns:
            True si escritura exitosa
        """
        if not self._conexion or not self._conexion.is_open:
            self._logger.warning("Puerto no conectado")
            return False
        
        try:
            self._conexion.write(datos)
            return True
        except serial.SerialException as exc:
            self._logger.error(f"Error escribir: {exc}")
            return False
    
    def iniciarLectura(self, callback: Callable) -> None:
        """Iniciar lectura asincrónica del puerto.
        
        Args:
            callback: Función que recibe bytes leídos
        """
        self._callback_datos = callback
        self._leyendo = True
        thread = threading.Thread(target=self._leerEnBucle, daemon=True)
        thread.start()
    
    def detenerLectura(self) -> None:
        """Detener lectura asincrónica."""
        self._leyendo = False
    
    def _leerEnBucle(self) -> None:
        """Bucle interno de lectura (privado)."""
        while self._leyendo:
            try:
                if self._conexion and self._conexion.in_waiting > 0:
                    datos = self._conexion.read(self._conexion.in_waiting)
                    if self._callback_datos:
                        self._callback_datos(datos)
            except serial.SerialException as exc:
                self._logger.error(f"Error lectura: {exc}")
                self._leyendo = False
```

### Ejemplo 2: Validadores

```python
# Archivo: validadores.py
# Proyecto: IDE ESP32-S31 - Módulo Herramientas
# Equipo: GRIS

"""Funciones de validación de entrada."""

import re
from config.constantes import VELOCIDADES_PERMITIDAS


def validarPuerto(puerto: str) -> bool:
    """Validar formato de puerto serie.
    
    Acepta formatos como:
    - Linux: /dev/ttyUSB0, /dev/ttyACM0
    - macOS: /dev/cu.usbserial-*, /dev/tty.usbserial-*
    - Windows: COM1, COM2, ..., COM9
    
    Args:
        puerto: Identificador del puerto
    
    Returns:
        True si puerto tiene formato válido
    """
    if not puerto or not isinstance(puerto, str):
        return False
    
    patrones = [
        r"^/dev/tty(USB\d+|ACM\d+)$",     # Linux
        r"^/dev/(cu|tty)\.usbserial.*",   # macOS
        r"^COM\d+$",                       # Windows
    ]
    
    return any(re.match(patron, puerto) for patron in patrones)


def validarVelocidad(velocidad: int) -> bool:
    """Validar que velocidad está permitida.
    
    Args:
        velocidad: Velocidad en baudios
    
    Returns:
        True si velocidad es válida
    """
    return isinstance(velocidad, int) and velocidad in VELOCIDADES_PERMITIDAS
```

---

## 8️⃣ Herramientas Automatizadas

### Configuración de Linting (pylint)

```ini
# .pylintrc
[MASTER]
disable=
    missing-module-docstring,
    too-many-arguments,

[FORMAT]
max-line-length=100
indent-string='    '

[DESIGN]
max-locals=10
max-arguments=6
```

### Configuración de Formateado (black)

```bash
# Command line
black --line-length 100 src/ pruebas/

# pyproject.toml
[tool.black]
line-length = 100
target-version = ['py311']
```

### Pre-commit Hooks

```yaml
# .pre-commit-config.yaml
repos:
  - repo: https://github.com/psf/black
    rev: 23.12.0
    hooks:
      - id: black
        language_version: python3.11
        args: [--line-length=100]
  
  - repo: https://github.com/PyCQA/isort
    rev: 5.13.2
    hooks:
      - id: isort
        args: [--profile=black]
  
  - repo: https://github.com/PyCQA/pylint
    rev: 3.0.3
    hooks:
      - id: pylint
        args: [--max-line-length=100]
```

### Script de Validación

```bash
#!/bin/bash
# scripts/validar_codigo.sh

set -e

echo "🔍 Verificando formato con black..."
black --check src/ pruebas/

echo "🔍 Verificando imports con isort..."
isort --check-only src/ pruebas/

echo "🔍 Ejecutando pylint..."
pylint src/ --max-line-length=100

echo "🔍 Ejecutando pruebas..."
pytest --cov=src pruebas/

echo "✅ Todas las validaciones pasaron"
```

---

## ✅ Checklist Final

Antes de hacer commit:

- [ ] Líneas ≤ 100 caracteres
- [ ] Funciones ≤ 50 líneas
- [ ] Nombres significativos (≥ 3 caracteres, excepto i,j,k)
- [ ] Constantes en UPPER_SNAKE_CASE
- [ ] Docstrings en todas las funciones públicas
- [ ] Comentarios en español con ortografía correcta
- [ ] Sin código comentado
- [ ] Manejo de excepciones con logging
- [ ] pylint: 0 warnings
- [ ] black: código formateado
- [ ] isort: imports ordenados
- [ ] Pruebas: 100% passing
- [ ] Cobertura > 80%

---

**Versión**: 1.0  
**Aprobado por**: Equipo GRIS  
**Próxima revisión**: Sprint 3 (6 de octubre de 2026)