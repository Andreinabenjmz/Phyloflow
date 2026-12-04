# 🧬 Bacterial Phylogenetic Trees

A friendly web application for building bacterial phylogenetic trees with
**MAFFT + IQ-TREE 2 or RAxML**, with optional phylogenetic placement via **pplacer/guppy**
and a **multi-locus (MLSA)** mode with a partitioned model. In the *Single gene* and *MLSA* modes you can choose **IQ-TREE 2** (ModelFinder + UFBoot + SH-aLRT) or **RAxML** as the tree engine; the full pplacer pipeline always uses RAxML because `taxit`/`pplacer` need the `RAxML_info` file.

Developed for the analysis of *Vibrio* and other bacterial genera
(*Pseudomonas*, *Serratia*, *Proteus*, *Staphylococcus*, *Helicobacter*, …)
from marine environmental samples.

📄 **[Versión en español abajo](#-versión-en-español)**

---

## Table of contents

1. [What this tool does](#1-what-this-tool-does)
2. [Before you start](#2-before-you-start)
3. [Installation — step by step](#3-installation--step-by-step)
4. [Running the app](#4-running-the-app)
5. [Using the app — step by step](#5-using-the-app--step-by-step)
6. [Input file requirements](#6-input-file-requirements)
7. [What you get (outputs)](#7-what-you-get-outputs)
8. [Troubleshooting](#8-troubleshooting)
9. [Citing and license](#9-citing-and-license)

---

## 1. What this tool does

You provide FASTA files with your DNA sequences; the app runs the complete
bioinformatic pipeline for you and gives you back publication-ready trees:

| Mode | What it does | When to use it |
|---|---|---|
| **Full pipeline (single gene + pplacer)** | Aligns reference + query sequences together (MAFFT), builds a backbone tree (RAxML with bootstrap — required by `taxit`/`pplacer`), creates a reference package (`taxit`) and places your environmental sequences onto the tree (`pplacer` + `guppy`) | You have a curated reference set (e.g. type strains) and want to place your own sequences onto that fixed tree — the classic 16S placement workflow |
| **Single gene: alignment + tree** | MAFFT alignment + tree with bootstrap (IQ-TREE 2 or RAxML, your choice) | Quick tree of any gene (16S, rpoB, gyrB, recA…), all sequences treated equally |
| **Multi-locus (MLSA concatenated)** | Aligns each gene separately, concatenates them (gap-filling missing strains) and runs IQ-TREE 2 (`-p`) or RAxML (`-q`) with one model per gene | Species-level phylogeny with housekeeping genes; includes published gene panels for *Vibrio*, *Pseudomonas*, *Staphylococcus*, *Helicobacter* and Enterobacteriaceae |

---

## 2. Before you start

You need **two things**:

### a) A Linux environment

The bioinformatics tools (especially pplacer) do not run on native Windows.
You need one of:

- **Linux** (any distribution) — nothing else to do ✅
- **macOS** — nothing else to do ✅
- **Windows** — install **WSL** (Windows Subsystem for Linux):
  1. Open the Windows Command Prompt (CMD) and run: `wsl --install`
  2. Restart your computer
  3. Open the new **Ubuntu** app from the Start menu and create your username/password
  4. From now on, do everything **inside that Ubuntu window** — it is a full Linux system inside Windows

> 💡 Already have WSL? Just open the **Ubuntu** app.

### b) Conda (package manager)

Conda installs all the bioinformatics tools for you. If you don't have it,
install **Miniconda** inside your Linux/WSL terminal:

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init bash
source ~/.bashrc
```

Check it works: `conda --version` should print something like `conda 24.x.x`.

---

## 3. Installation — step by step

Open your Linux/WSL terminal and run these **4 commands**, one at a time:

```bash
# 1. Download the code
git clone https://github.com/Andreinabenjmz/arboles-filogeneticos.git

# 2. Enter the folder
cd arboles-filogeneticos

# 3. Create the environment with ALL tools (mafft, raxml, taxit, pplacer, guppy)
#    (this takes a few minutes the first time)
conda env create -f environment.yml

# 4. Activate the environment
conda activate filogenia
```

✅ **Installation check** — run:

```bash
which mafft raxmlHPC taxit pplacer guppy
```

Every command should print a path (e.g. `/home/you/miniconda3/envs/filogenia/bin/mafft`).
If any prints nothing, run: `conda install -c bioconda -c conda-forge mafft raxml iqtree taxtastic pplacer`

> 📌 **No git?** You can also download the code as a ZIP: on the GitHub page click
> the green **Code** button → **Download ZIP**, unzip it, and `cd` into the folder.

---

## 4. Running the app

Every time you want to use the app, you only need **2 commands**:

```bash
conda activate filogenia                          # skip if already active
streamlit run app_arboles_filogeneticos.py
```

Then open your browser at **http://localhost:8501**

- On WSL: open that address in your normal Windows browser.
- The terminal must stay open while you use the app. To stop it: `Ctrl+C`.
- The message `gio: http://localhost:8501: Operation not supported` is **harmless**
  (WSL just can't auto-open a browser) — ignore it.

---

## 5. Using the app — step by step

1. **Choose the analysis mode** in the left sidebar (see the table in section 1).
2. **Adjust parameters** if needed (defaults are fine for most cases):
   evolutionary model (GTRGAMMA), bootstrap replicates (1000), random seeds, threads.
3. **Upload your FASTA files** (see section 6 for format requirements).
4. Click **🚀 Run analysis**.
5. Watch the **live log** — you will see the same MAFFT/RAxML/pplacer output as
   in a terminal. Each step is checked; if something fails, the app tells you where.
6. When finished: view the **trees** in the page and **download** all result files.
7. For a new analysis, click **🔄 Reiniciar / nuevo árbol** in the sidebar.

**Sidebar extras:**
- **🔍 Comprobar dependencias** — verifies that mafft/IQ-TREE 2/RAxML/taxit/pplacer/guppy are installed.
- **IDs duplicados** (full pipeline only) — what to do if the same ID appears in both
  files: stop and warn, rename them in the queries (`_amb` suffix), or remove them.

---

## 6. Input file requirements

- Plain **FASTA** format (`.fasta`, `.fa`, `.fna`).
- **Unique IDs**: the ID is the first word of each header (up to the first space).
  - Full pipeline: no ID may appear in *both* the reference and query files.
  - Multi-locus: strain IDs must be **identical across gene files** (same spelling);
    strains missing a gene are gap-filled automatically.
- At least **4 sequences** to build a tree (3 per gene in multi-locus mode).
- Parentheses in headers are replaced automatically (RAxML does not accept them).

---

## 7. What you get (outputs)

All downloadable from the results page:

| File | Content |
|---|---|
| `todo_alineado.fasta` / `concatenado.fasta` | MAFFT alignment (single / concatenated multi-locus) |
| `RAxML_bipartitions.*` / `*.treefile` | Tree in Newick format **with bootstrap values** (RAxML / IQ-TREE 2) |
| `RAxML_info.*` / `*.iqtree` | Model statistics and run details (RAxML / IQ-TREE 2) |
| `particiones.txt` | Partition file used for multi-locus RAxML |
| `*.refpkg.zip` | Reference package (reusable: place more sequences later without rebuilding the backbone) |
| `resultado.jplace` | pplacer placement file (for further guppy analyses) |
| `arbol_final.nwk` | **Final tree** with placed sequences |
| `edpl.csv` | EDPL value per placement (lower = more confident) |
| Execution log | Complete record of every command and its output |

Trees are drawn inside the app for a quick check. For **publication-quality
figures**, open the `.nwk` file in [iTOL](https://itol.embl.de) or FigTree.

---

## 8. Troubleshooting

| Problem | Cause | Fix |
|---|---|---|
| `"conda" no se reconoce` / `conda: command not found` | Conda not installed or terminal not reloaded | Install Miniconda (section 2b), then `source ~/.bashrc` |
| `streamlit: command not found` | Environment not activated | `conda activate filogenia` first |
| App warns about **Windows** | Running on native Windows | Run it inside WSL (section 2a) |
| `IDs repetidos entre referencias y ambientales` | Same ID in both files | Remove/rename duplicates (section 6) or use the sidebar option |
| MAFFT or RAxML fails | Tool missing or malformed FASTA | Check **🔍 Comprobar dependencias**; validate your FASTA |
| Browser can't open `localhost:8501` | WSL networking quirk | Use the **Network URL** shown in the terminal instead |
| `git: command not found` | Git not installed | `sudo apt install git`, or download the ZIP (section 3) |

---

## 9. Citing and license

If you use this app in a publication, please cite the **underlying tools**
(MAFFT, IQ-TREE 2, RAxML, pplacer) and mention this repository as software availability:

> Analyses were automated with a custom Streamlit application available at
> https://github.com/Andreinabenjmz/arboles-filogeneticos

Released under the **MIT License**.

---
---

# 🧬 Versión en español

Aplicación web para construir árboles filogenéticos bacterianos con **MAFFT + IQ-TREE 2 o RAxML**,
con colocación filogenética opcional mediante **pplacer/guppy** y modo **multigen
(MLSA)** con modelo particionado. En los modos «Un gen» y «Multigen» puedes elegir **IQ-TREE 2** (ModelFinder + UFBoot + SH-aLRT) o **RAxML** como motor del árbol; el pipeline completo con pplacer siempre usa RAxML porque `taxit`/`pplacer` necesitan el archivo `RAxML_info`.

## 1. Qué hace la herramienta

Tú proporcionas archivos FASTA; la app ejecuta todo el pipeline y te devuelve los
árboles listos para publicar:

| Modo | Qué hace | Cuándo usarlo |
|---|---|---|
| **Pipeline completo (un gen + pplacer)** | Alinea referencias + consultas juntas, construye el backbone con RAxML (bootstrap — requerido por `taxit`/`pplacer`), crea el reference package y coloca tus secuencias ambientales en el árbol | Tienes referencias curadas (p. ej. cepas tipo) y quieres colocar tus secuencias sobre ese árbol fijo — el flujo clásico de 16S |
| **Un gen: alineamiento + árbol** | Alineamiento MAFFT + árbol con bootstrap (IQ-TREE 2 o RAxML, a elegir) | Árbol rápido de cualquier gen, todas las secuencias por igual |
| **Multigen (MLSA concatenado)** | Alinea cada gen por separado, los concatena y corre IQ-TREE 2 (`-p`) o RAxML (`-q`) con un modelo por gen | Filogenia a nivel de especie con genes housekeeping; incluye paneles publicados para *Vibrio*, *Pseudomonas*, *Staphylococcus*, *Helicobacter* y Enterobacteriaceae |

## 2. Antes de empezar

Necesitas **dos cosas**:

**a) Un entorno Linux.** pplacer no funciona en Windows nativo. Opciones:

- **Linux** o **macOS** — listo ✅
- **Windows** — instala **WSL**:
  1. Abre CMD y ejecuta: `wsl --install`
  2. Reinicia el equipo
  3. Abre la app **Ubuntu** del menú inicio y crea tu usuario/contraseña
  4. Desde ahora, haz todo **dentro de esa ventana de Ubuntu**

**b) Conda.** Si no lo tienes, instala Miniconda en la terminal de Linux/WSL:

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init bash
source ~/.bashrc
```

Verifica con `conda --version`.

## 3. Instalación — paso a paso

Ejecuta estos **4 comandos**, uno por uno:

```bash
# 1. Descargar el código
git clone https://github.com/Andreinabenjmz/arboles-filogeneticos.git

# 2. Entrar a la carpeta
cd arboles-filogeneticos

# 3. Crear el entorno con TODAS las herramientas (tarda unos minutos la primera vez)
conda env create -f environment.yml

# 4. Activar el entorno
conda activate filogenia
```

✅ **Comprobación:** `which mafft raxmlHPC taxit pplacer guppy` — cada comando debe
mostrar una ruta. Si alguno no muestra nada:
`conda install -c bioconda -c conda-forge mafft raxml iqtree taxtastic pplacer`

> 📌 **¿Sin git?** En la página de GitHub: botón verde **Code** → **Download ZIP**,
> descomprime y entra a la carpeta con `cd`.

## 4. Ejecutar la app

Cada vez que quieras usarla, solo **2 comandos**:

```bash
conda activate filogenia
streamlit run app_arboles_filogeneticos.py
```

Abre **http://localhost:8501** en tu navegador (en WSL, el navegador normal de Windows).
La terminal debe permanecer abierta; para cerrar la app: `Ctrl+C`.
El mensaje `gio: ... Operation not supported` es inofensivo — ignóralo.

## 5. Usar la app — paso a paso

1. **Elige el modo** en la barra lateral izquierda.
2. **Ajusta los parámetros** si lo necesitas (los valores por defecto sirven para
   la mayoría de los casos): modelo evolutivo, réplicas bootstrap (1000), semillas, hilos.
3. **Sube tus archivos FASTA** (requisitos en la sección 6).
4. Pulsa **🚀 Ejecutar análisis**.
5. Observa el **registro en vivo**: verás la salida de MAFFT/RAxML/pplacer como en
   una terminal. Si algo falla, la app te dice en qué paso.
6. Al terminar: revisa los **árboles** dibujados y **descarga** los resultados.
7. Para un análisis nuevo: **🔄 Reiniciar / nuevo árbol** en la barra lateral.

**Extras de la barra lateral:**
- **🔍 Comprobar dependencias** — verifica que las herramientas estén instaladas.
- **IDs duplicados** (solo pipeline completo) — qué hacer si un ID aparece en ambos
  archivos: detener y avisar, renombrarlos (sufijo `_amb`) o eliminarlos de ambientales.

## 6. Requisitos de los archivos de entrada

- Formato **FASTA** estándar (`.fasta`, `.fa`, `.fna`).
- **IDs únicos**: el ID es la primera palabra del encabezado (hasta el primer espacio).
  - Pipeline completo: ningún ID puede estar en los dos archivos a la vez.
  - Multigen: los IDs de cepa deben ser **idénticos en todos los archivos de genes**;
    si a una cepa le falta un gen, se rellena con gaps automáticamente.
- Mínimo **4 secuencias** para construir un árbol (3 por gen en modo multigen).
- Los paréntesis en los encabezados se reemplazan automáticamente (RAxML no los acepta).

## 7. Qué obtienes (salidas)

| Archivo | Contenido |
|---|---|
| `todo_alineado.fasta` / `concatenado.fasta` | Alineamiento MAFFT (un gen / concatenado multigen) |
| `RAxML_bipartitions.*` / `*.treefile` | Árbol Newick **con valores de bootstrap** (RAxML / IQ-TREE 2) |
| `RAxML_info.*` / `*.iqtree` | Estadísticas del modelo y de la corrida (RAxML / IQ-TREE 2) |
| `particiones.txt` | Archivo de particiones del RAxML multigen |
| `*.refpkg.zip` | Reference package (reutilizable para colocar más secuencias después) |
| `resultado.jplace` | Archivo de colocación de pplacer |
| `arbol_final.nwk` | **Árbol final** con las secuencias colocadas |
| `edpl.csv` | EDPL por colocación (más bajo = más confiable) |
| Registro completo | Todos los comandos ejecutados y su salida |

Los árboles se dibujan en la app para una revisión rápida. Para **figuras de
publicación**, abre el `.nwk` en [iTOL](https://itol.embl.de) o FigTree.

## 8. Solución de problemas

| Problema | Causa | Solución |
|---|---|---|
| `conda: command not found` | Conda no instalado o terminal no recargada | Instala Miniconda (2b) y `source ~/.bashrc` |
| `streamlit: command not found` | Entorno no activado | `conda activate filogenia` primero |
| La app avisa que estás en **Windows** | Ejecutándola en Windows nativo | Ejecuta dentro de WSL (2a) |
| `IDs repetidos entre referencias y ambientales` | Mismo ID en ambos archivos | Elimina/renombra duplicados (sección 6) o usa la opción de la barra lateral |
| MAFFT o RAxML falla | Herramienta ausente o FASTA mal formado | Revisa **🔍 Comprobar dependencias**; valida tu FASTA |
| El navegador no abre `localhost:8501` | Peculiaridad de red de WSL | Usa la **Network URL** que muestra la terminal |
| `git: command not found` | Git no instalado | `sudo apt install git`, o descarga el ZIP (sección 3) |

## 9. Citación y licencia

Si usas esta app en una publicación, cita las **herramientas subyacentes**
(MAFFT, IQ-TREE 2, RAxML, pplacer) y menciona este repositorio como disponibilidad de software:

> Los análisis se automatizaron con una aplicación desarrollada en Streamlit,
> disponible en https://github.com/Andreinabenjmz/arboles-filogeneticos

Publicada bajo licencia **MIT**.
