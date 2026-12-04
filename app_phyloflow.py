# -*- coding: utf-8 -*-
"""
App Streamlit: Árboles filogenéticos bacterianos con MAFFT + IQ-TREE 2 / RAxML (+ pplacer/guppy)

Modos:
  1. Pipeline completo (un gen): MAFFT -> RAxML -> taxit -> pplacer -> guppy
     (el backbone se construye siempre con RAxML: taxit/pplacer consumen su
     archivo de estadísticas RAxML_info; IQ-TREE no genera ese formato)
  2. Un gen: MAFFT + IQ-TREE 2 (ModelFinder + UFBoot) o RAxML
  3. Multigen (MLSA): alinea cada gen, concatena y corre IQ-TREE 2 (-p)
     o RAxML particionado (-q)

Ejecutar con: streamlit run app_phyloflow.py
"""

import io
import platform
import re
import shutil
import subprocess
import tempfile
import zipfile
from collections import Counter
from pathlib import Path

import streamlit as st

if platform.system() == "Windows":
    st.warning(
        "⚠️ Estás ejecutando la app en **Windows nativo**. MAFFT, IQ-TREE, RAxML, taxit, pplacer y "
        "guppy son programas de Linux/macOS y **pplacer no existe para Windows**. Instala y "
        "ejecuta la app dentro de **WSL (Ubuntu)** o en tu máquina Ubuntu (LabMicro), y abre "
        "http://localhost:8501 desde el navegador de Windows. La interfaz cargará, pero los "
        "análisis fallarán aquí."
    )

# ---------------------------------------------------------------------------
# Configuración de página
# ---------------------------------------------------------------------------

st.set_page_config(
    page_title="PhyloFlow — Árboles filogenéticos bacterianos",
    page_icon="🧬",
    layout="wide",
)

st.title("🧬 PhyloFlow — Árboles filogenéticos bacterianos (MAFFT + IQ-TREE 2 / RAxML)")
st.caption(
    "Un gen con pplacer · un gen simple · o multigen concatenado (MLSA) particionado"
)

# ---------------------------------------------------------------------------
# Paneles de genes por género (esquemas publicados)
# ---------------------------------------------------------------------------
PANELES = {
    "Vibrio / Vibrionaceae — MLSA 9 genes (Sawabe 2007/2013)": {
        "genes": ["16S_rRNA", "ftsZ", "gapA", "gyrB", "mreB", "pyrH", "recA", "rpoA", "topA"],
        "nota": "Panel clásico para definir clados en Vibrionaceae (Sawabe et al., J. Bacteriol. 2007; Sawabe et al. 2013).",
    },
    "Vibrio grupo central — 7 genes (Pascual 2010)": {
        "genes": ["16S_rRNA", "recA", "pyrH", "rpoD", "gyrB", "rctB", "toxR"],
        "nota": "Pascual et al., IJSEM 2010. rpoD y toxR son los más resolutivos; rpoD+rctB+toxR bastan para identificación práctica.",
    },
    "Pseudomonas — MLSA 4 genes (Mulet 2010)": {
        "genes": ["16S_rRNA", "gyrB", "rpoD", "rpoB"],
        "nota": "Mulet et al. 2010 (~3700 nt concatenados). rpoD es el gen más discriminante; con 16S+gyrB+rpoD suele bastar.",
    },
    "Staphylococcus aureus — MLST (Enright 2000, PubMLST)": {
        "genes": ["arcC", "aroE", "glpF", "gmk", "pta", "tpi", "yqiL"],
        "nota": "Esquema MLST clásico de S. aureus. Los perfiles alélicos se consultan en pubmlst.org.",
    },
    "Helicobacter pylori — MLST (Achtman 1999, PubMLST)": {
        "genes": ["atpA", "efp", "mutY", "ppa", "trpC", "ureI", "yphC"],
        "nota": "Esquema MLST de H. pylori. Ojo: H. pylori es muy recombinante; interpreta el concatenado con cautela.",
    },
    "Enterobacteriaceae general (Serratia, Proteus, etc.)": {
        "genes": ["16S_rRNA", "gyrB", "rpoB", "atpD", "infB", "recA"],
        "nota": "Marcadores housekeeping de uso común en enterobacterias. Revisa pubmlst.org por si tu género tiene esquema propio.",
    },
    "Personalizado": {"genes": [], "nota": "Define tus propios genes abajo."},
}

# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------

def parse_fasta(path_or_bytes):
    """Devuelve dict {id: secuencia}. El id es la primera palabra del header."""
    if isinstance(path_or_bytes, (bytes, bytearray)):
        text = path_or_bytes.decode("utf-8", errors="replace")
    else:
        text = Path(path_or_bytes).read_text()
    seqs, name = {}, None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0].replace("(", "_").replace(")", "_")
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(seqs: dict, path: Path, wrap: int = 80):
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), wrap):
                fh.write(seq[i:i + wrap] + "\n")


def limpiar_caracteres(path: Path):
    """Equivalente a: sed -i 's/(/_/g; s/)/_/g' archivo.fasta"""
    texto = path.read_text()
    texto = texto.replace("(", "_").replace(")", "_")
    path.write_text(texto)


def run_cmd(cmd, cwd, log_box, log, descripcion):
    """Ejecuta un comando y vuelca stdout/stderr al log en pantalla."""
    log.append(f"\n{'=' * 70}\n$ {' '.join(str(c) for c in cmd)}\n# {descripcion}\n{'=' * 70}")
    log_box.code("".join(log), language="bash")
    proc = subprocess.run(
        [str(c) for c in cmd], cwd=cwd,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    log.append(proc.stdout or "")
    log.append(f"[código de salida: {proc.returncode}]\n")
    log_box.code("".join(log), language="bash")
    return proc.returncode == 0, proc.stdout


def run_mafft(bin_mafft, entrada, salida, cwd, log_box, log):
    """Alinea con mafft --auto (MAFFT escribe su progreso en stderr)."""
    log.append(f"\n$ {bin_mafft} --auto {entrada} > {salida}\n")
    with open(Path(cwd) / salida, "w") as out_fa:
        proc = subprocess.run([bin_mafft, "--auto", entrada],
                              cwd=cwd, stdout=out_fa,
                              stderr=subprocess.PIPE, text=True)
    log.append(proc.stderr or "")
    log.append(f"[código de salida: {proc.returncode}]\n")
    log_box.code("".join(log), language="bash")
    return proc.returncode == 0 and (Path(cwd) / salida).stat().st_size > 0


def zip_carpeta(carpeta: Path) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(carpeta.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(carpeta.parent))
    return buf.getvalue()


def zip_archivos(archivos: dict) -> bytes:
    """archivos: {nombre_en_zip: ruta_local}"""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for nombre, ruta in archivos.items():
            z.write(ruta, nombre)
    return buf.getvalue()


def dibujar_arbol(newick_str: str, titulo: str):
    """Dibuja un árbol Newick con Bio.Phylo + matplotlib."""
    try:
        from io import StringIO
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from Bio import Phylo

        tree = Phylo.read(StringIO(newick_str), "newick")
        n_taxa = len(tree.get_terminals())
        fig, ax = plt.subplots(figsize=(10, max(5, n_taxa * 0.28)))
        Phylo.draw(tree, axes=ax, do_show=False)
        ax.set_title(titulo)
        st.pyplot(fig)
        plt.close(fig)
    except ImportError:
        st.warning("Instala biopython y matplotlib para visualizar el árbol "
                   "(pip install biopython matplotlib). Aquí tienes el Newick:")
        st.code(newick_str, language="text")


# ---------------------------------------------------------------------------
# Barra lateral: modo y parámetros
# ---------------------------------------------------------------------------
st.sidebar.header("⚙️ Parámetros")

modo = st.sidebar.radio(
    "Modo de análisis",
    [
        "Pipeline completo (un gen + pplacer)",
        "Un gen: alineamiento + RAxML",
        "Multigen (MLSA concatenado)",
    ],
    help="Pipeline completo: reproduce tu flujo con taxit/pplacer/guppy (p. ej. 16S con pplacer).\n"
         "Un gen: alinea y construye el árbol con IQ-TREE 2 o RAxML (cualquier gen, no solo 16S).\n"
         "Multigen: alinea varios genes housekeeping, los concatena y corre el motor elegido "
         "con particiones (un modelo por gen).",
)
pipeline_completo = modo.startswith("Pipeline")
modo_multigen = modo.startswith("Multigen")

# --- Motor de inferencia filogenética --------------------------------------
# En el pipeline completo el backbone se construye SIEMPRE con RAxML:
# taxit create (--tree-stats) consume el formato RAxML_info, que IQ-TREE no
# genera. En los otros dos modos se puede elegir el motor.
if pipeline_completo:
    motor = "RAxML"
    st.sidebar.info(
        "En el pipeline con pplacer el backbone se corre con **RAxML** "
        "(taxit/pplacer necesitan el archivo `RAxML_info`). IQ-TREE 2 está "
        "disponible en los modos «Un gen» y «Multigen»."
    )
else:
    motor = st.sidebar.radio(
        "Motor del árbol",
        ["IQ-TREE 2", "RAxML"],
        help="IQ-TREE 2: selección automática de modelo (ModelFinder) + UFBoot, "
             "todo en un comando. RAxML: flujo clásico (-f a) con modelo fijo.",
    )
usa_iqtree = motor.startswith("IQ-TREE")

if usa_iqtree:
    modelo_iq = st.sidebar.text_input(
        "Modelo IQ-TREE (-m)", value="MFP",
        help="MFP = ModelFinder Plus (selección automática del mejor modelo, "
             "recomendado). También puedes fijar uno, p. ej. GTR+F+G o GTR+F+I+G4.",
    )
    n_boot_iq = st.sidebar.number_input(
        "Réplicas UFBoot (-B)", min_value=100, max_value=100000, value=1000, step=500,
        help="Ultrafast bootstrap de IQ-TREE. 1000 es lo estándar para publicación.",
    )
    alrt_iq = st.sidebar.checkbox(
        "Añadir SH-aLRT (-alrt 1000)", value=True,
        help="Soporte SH-aLRT además de UFBoot. Recomendado para publicación.",
    )
    semilla_iq = st.sidebar.number_input("Semilla (-seed)", value=12345, step=1)
else:
    modelo = st.sidebar.selectbox("Modelo de evolución (-m)", ["GTRGAMMA", "GTRGAMMAI", "GTRCAT"])
    n_boot = st.sidebar.number_input("Réplicas bootstrap (-N)", min_value=10, max_value=10000, value=1000, step=100)
    semilla_p = st.sidebar.number_input("Semilla parsimonia (-p)", value=12345, step=1)
    semilla_x = st.sidebar.number_input("Semilla bootstrap (-x)", value=54321, step=1)
hilos = st.sidebar.number_input("Hilos / threads", min_value=1, max_value=64, value=4)

if pipeline_completo:
    locus = st.sidebar.text_input("Locus (taxit -l)", value="16S",
                                  help="Es solo una etiqueta para el reference package; sirve para cualquier gen.")
    nombre_refpkg = st.sidebar.text_input("Nombre del refpkg", value="mi_paquete.refpkg")
    politica_dup = st.sidebar.selectbox(
        "IDs duplicados entre referencias y ambientales",
        ["Detener y avisar", "Renombrar en ambientales (sufijo _amb)", "Eliminarlos de ambientales"],
        help="Qué hacer si el mismo ID aparece en ambos archivos. Renombrar conserva la "
             "secuencia en los dos lados; eliminar la quita de ambientales.",
    )

st.sidebar.subheader("Ejecutables")
bin_mafft = st.sidebar.text_input("mafft", value="mafft")
bin_iqtree = st.sidebar.text_input(
    "IQ-TREE 2", value="iqtree2",
    help="iqtree2 (bioconda/descarga oficial). Si lo instalaste con apt "
         "(Debian/Ubuntu), el binario se llama simplemente 'iqtree'.")
bin_raxml = st.sidebar.text_input("RAxML", value="raxmlHPC",
                                  help="raxmlHPC, raxmlHPC-PTHREADS-SSE3, raxmlHPC-AVX, etc.")
if pipeline_completo:
    bin_taxit = st.sidebar.text_input("taxit", value="taxit")
    bin_pplacer = st.sidebar.text_input("pplacer", value="pplacer")
    bin_guppy = st.sidebar.text_input("guppy", value="guppy")

# Comprobación de dependencias
with st.sidebar.expander("🔍 Comprobar dependencias"):
    bins = {"mafft": bin_mafft, motor: bin_iqtree if usa_iqtree else bin_raxml}
    if not pipeline_completo:
        # mostrar ambos motores aunque solo uno esté activo
        bins = {"mafft": bin_mafft, "IQ-TREE 2": bin_iqtree, "RAxML": bin_raxml}
    if pipeline_completo:
        bins.update({"taxit": bin_taxit, "pplacer": bin_pplacer, "guppy": bin_guppy})
    for nombre, b in bins.items():
        ruta = shutil.which(b)
        st.write(f"{'✅' if ruta else '❌'} **{nombre}** ({b})" + (f" → `{ruta}`" if ruta else " → no encontrado"))

st.sidebar.markdown("---")
if st.sidebar.button("🔄 Reiniciar / nuevo árbol", use_container_width=True,
                     help="Limpia los resultados actuales para empezar un análisis nuevo"):
    st.session_state.clear()
    st.rerun()


def preparar_raxml(bin_raxml, modelo, alineamiento, nombre, semilla_p, semilla_x,
                   n_boot, hilos, particiones=None):
    """Construye el comando de RAxML (-f a, con o sin -q)."""
    cmd = [bin_raxml, "-m", modelo, "-s", alineamiento, "-n", nombre,
           "-p", str(semilla_p), "-x", str(semilla_x), "-N", str(int(n_boot)), "-f", "a"]
    if particiones:
        cmd += ["-q", particiones]
    if "PTHREADS" in bin_raxml.upper():
        cmd += ["-T", str(int(hilos))]
    return cmd


def limpiar_info_raxml(workdir, nombre="backbone"):
    """grep -v 'Partition: 0 with name: No Name Provided' RAxML_info"""
    info = (workdir / f"RAxML_info.{nombre}").read_text(errors="replace")
    limpio = "\n".join(
        l for l in info.splitlines()
        if "with name: No Name Provided" not in l
    ) + "\n"
    (workdir / f"RAxML_info_clean.{nombre}").write_text(limpio)
    return info


def preparar_iqtree(bin_iqtree, modelo_iq, alineamiento, prefix, n_boot_iq,
                    alrt_iq, semilla_iq, particiones=None):
    """Construye el comando de IQ-TREE 2.

    iqtree2 -s aln -m MFP -B 1000 -alrt 1000 -nt AUTO --prefix <prefix>
    Con -p <particiones> acepta el mismo archivo de particiones estilo RAxML
    (DNA, gen = inicio-fin) que se usa con RAxML -q.
    """
    cmd = [bin_iqtree, "-s", alineamiento, "-m", modelo_iq,
           "-B", str(int(n_boot_iq)), "-nt", "AUTO", "-seed", str(int(semilla_iq)),
           "--prefix", prefix]
    if alrt_iq:
        cmd += ["-alrt", "1000"]
    if particiones:
        cmd += ["-p", particiones]
    return cmd


# ===========================================================================
# MODO MULTIGEN (MLSA)
# ===========================================================================
if modo_multigen:
    st.header("🧩 Multigen (MLSA concatenado)")
    st.info(
        "Sube **un FASTA por gen** con todas tus cepas (referencias + ambientales juntas, "
        "IDs únicos e idénticos entre genes). La app alinea cada gen con MAFFT, concatena "
        "rellenando con gaps los taxones que falten en algún gen, y corre el motor elegido "
        "(IQ-TREE 2 o RAxML) con un archivo de particiones (un modelo por gen). "
        "pplacer no se usa aquí porque está pensado para un solo locus."
    )

    panel_elegido = st.selectbox("Panel de genes", list(PANELES.keys()))
    if panel_elegido == "Personalizado":
        genes_txt = st.text_input(
            "Genes (separados por comas)",
            value="gyrB, rpoB, recA",
            help="Los nombres deben coincidir con los archivos que subirás (sin espacios).",
        )
        genes_panel = [g.strip().replace(" ", "_") for g in genes_txt.split(",") if g.strip()]
        st.caption("Verifica en la literatura o en pubmlst.org el esquema recomendado para tu género.")
    else:
        genes_panel = PANELES[panel_elegido]["genes"]
        st.caption(f"📚 {PANELES[panel_elegido]['nota']}")

    if genes_panel:
        st.write(f"**Genes del panel ({len(genes_panel)}):** " + ", ".join(f"`{g}`" for g in genes_panel))
        uploads = {}
        cols = st.columns(3)
        for i, gen in enumerate(genes_panel):
            with cols[i % 3]:
                uploads[gen] = st.file_uploader(
                    f"📁 {gen}.fasta", type=["fasta", "fa", "fna", "fas"], key=f"up_{gen}")
        n_subidos = sum(1 for u in uploads.values() if u is not None)
        st.write(f"Genes con archivo: **{n_subidos} / {len(genes_panel)}** "
                 "(mínimo 2 para concatenar)")

        if st.button("🚀 Ejecutar análisis multigen", disabled=n_subidos < 2, type="primary"):
            workdir = Path(tempfile.mkdtemp(prefix="mlsa_"))
            st.info(f"Directorio de trabajo: `{workdir}`")
            log, log_box, salidas = [], st.empty(), {}

            genes_usados = [g for g, u in uploads.items() if u is not None]

            # --- 1. Alinear cada gen --------------------------------------
            aln_por_gen = {}
            stats_genes = []
            for gen in genes_usados:
                with st.status(f"🧬 Alineando gen `{gen}`…", expanded=False) as estado:
                    seqs = parse_fasta(uploads[gen].getvalue())
                    if len(seqs) < 3:
                        st.error(f"El gen `{gen}` tiene menos de 3 secuencias.")
                        st.stop()
                    write_fasta(seqs, workdir / f"{gen}.fasta")
                    if not run_mafft(bin_mafft, f"{gen}.fasta", f"{gen}_aln.fasta",
                                     workdir, log_box, log):
                        st.error(f"MAFFT falló con el gen `{gen}`. Revisa el registro.")
                        st.stop()
                    aln = parse_fasta(workdir / f"{gen}_aln.fasta")
                    longitudes = {len(s) for s in aln.values()}
                    if len(longitudes) != 1:
                        st.error(f"El alineamiento de `{gen}` tiene longitudes distintas.")
                        st.stop()
                    aln_por_gen[gen] = aln
                    stats_genes.append({"Gen": gen, "Secuencias": len(aln),
                                        "Longitud alineada": longitudes.pop()})
                    estado.update(label=f"🧬 `{gen}` alineado ✔", state="complete")

            st.subheader("📏 Resumen por gen")
            st.table(stats_genes)

            # --- 2. Concatenar con gaps para taxones faltantes ------------
            with st.status("🔗 Concatenando genes…", expanded=True) as estado:
                taxones = sorted(set().union(*[set(a) for a in aln_por_gen.values()]))
                if len(taxones) < 4:
                    st.error("Se necesitan al menos 4 taxones en total para un árbol.")
                    st.stop()
                longitudes = {g: len(next(iter(a.values()))) for g, a in aln_por_gen.items()}
                faltantes = {g: sorted(set(taxones) - set(a)) for g, a in aln_por_gen.items()}
                faltantes = {g: f for g, f in faltantes.items() if f}
                if faltantes:
                    avisos = "; ".join(f"`{g}`: falta en {len(f)} taxón(es)" for g, f in faltantes.items())
                    st.warning(f"Datos incompletos — se rellenará con gaps. {avisos}")
                concat, particiones, pos = {}, [], 1
                for gen in genes_usados:
                    L = longitudes[gen]
                    particiones.append(f"DNA, {gen} = {pos}-{pos + L - 1}")
                    pos += L
                for t in taxones:
                    concat[t] = "".join(aln_por_gen[g].get(t, "-" * longitudes[g])
                                        for g in genes_usados)
                write_fasta(concat, workdir / "concatenado.fasta")
                limpiar_caracteres(workdir / "concatenado.fasta")
                (workdir / "particiones.txt").write_text("\n".join(particiones) + "\n")
                st.write(f"Taxones: **{len(taxones)}** · Longitud concatenada: "
                         f"**{pos - 1}** bp · Genes: **{len(genes_usados)}**")
                with st.expander("📄 Archivo de particiones"):
                    st.code("\n".join(particiones), language="text")
                estado.update(label="🔗 Concatenado completado ✔", state="complete")

            # --- 3. Árbol particionado (IQ-TREE o RAxML) -------------------
            if usa_iqtree:
                with st.status(f"🌳 IQ-TREE 2 particionado (-m {modelo_iq}, -p, -B {n_boot_iq})… puede tardar",
                               expanded=True) as estado:
                    cmd = preparar_iqtree(bin_iqtree, modelo_iq, "concatenado.fasta", "mlsa",
                                          n_boot_iq, alrt_iq, semilla_iq,
                                          particiones="particiones.txt")
                    ok, _ = run_cmd(cmd, workdir, log_box, log,
                                    "IQ-TREE 2: ModelFinder + mejor árbol + UFBoot, un modelo por gen")
                    if not ok or not (workdir / "mlsa.treefile").exists():
                        st.error("IQ-TREE falló. Revisa el registro.")
                        st.stop()
                    estado.update(label="🌳 IQ-TREE 2 completado ✔", state="complete")

                arbol = (workdir / "mlsa.treefile").read_text().strip()
                salidas["mlsa.treefile"] = arbol.encode()
                salidas["mlsa.iqtree"] = (workdir / "mlsa.iqtree").read_bytes()
            else:
                with st.status(f"🌳 RAxML particionado (-m {modelo}, -q, -N {n_boot})… puede tardar",
                               expanded=True) as estado:
                    cmd = preparar_raxml(bin_raxml, modelo, "concatenado.fasta", "mlsa",
                                         semilla_p, semilla_x, n_boot, hilos,
                                         particiones="particiones.txt")
                    ok, _ = run_cmd(cmd, workdir, log_box, log,
                                    "RAxML: mejor árbol + bootstrap, un modelo por gen")
                    if not ok or not (workdir / "RAxML_bipartitions.mlsa").exists():
                        st.error("RAxML falló. Revisa el registro.")
                        st.stop()
                    estado.update(label="🌳 RAxML completado ✔", state="complete")

                info = limpiar_info_raxml(workdir, "mlsa")
                arbol = (workdir / "RAxML_bipartitions.mlsa").read_text().strip()
                salidas["RAxML_bipartitions.mlsa"] = arbol.encode()
                salidas["RAxML_info.mlsa"] = info.encode()

            salidas["concatenado.fasta"] = (workdir / "concatenado.fasta").read_bytes()
            salidas["particiones.txt"] = (workdir / "particiones.txt").read_bytes()
            salidas["alineamientos_por_gen.zip"] = zip_archivos(
                {f"{g}_aln.fasta": workdir / f"{g}_aln.fasta" for g in genes_usados})

            st.session_state.update({
                "salidas": salidas, "arbol_backbone": arbol,
                "arbol_final": None, "log": "".join(log),
                "modo_resultado": modo, "motor_resultado": motor,
            })
            st.success("🎉 ¡Análisis multigen completado!")


# ===========================================================================
# MODOS DE UN GEN (pipeline completo o simple)
# ===========================================================================
else:
    st.caption("ℹ️ Este modo funciona con **cualquier gen** (16S, rpoB, gyrB, recA, etc.), "
               "no solo 16S. Para concatenar varios genes usa el modo Multigen (MLSA).")

    if pipeline_completo:
        col1, col2 = st.columns(2)
        with col1:
            up_ref = st.file_uploader("📁 referencias.fasta (backbone)", type=["fasta", "fa", "fna", "fas"])
        with col2:
            up_amb = st.file_uploader("📁 ambientales.fasta (a colocar)", type=["fasta", "fa", "fna", "fas"])
        listo = up_ref is not None and up_amb is not None
    else:
        up_ref = None
        up_amb = st.file_uploader("📁 Archivo FASTA con todas las secuencias", type=["fasta", "fa", "fna", "fas"])
        listo = up_amb is not None

    if st.button("🚀 Ejecutar análisis", disabled=not listo, type="primary"):
        workdir = Path(tempfile.mkdtemp(prefix="filogenia_"))
        st.info(f"Directorio de trabajo: `{workdir}`")
        log, log_box, salidas = [], st.empty(), {}

        # --- 1. Guardar archivos subidos ----------------------------------
        with st.status("1️⃣ Preparando archivos…", expanded=True) as estado:
            if pipeline_completo:
                ref_seqs = parse_fasta(up_ref.getvalue())
                amb_seqs = parse_fasta(up_amb.getvalue())
                write_fasta(ref_seqs, workdir / "referencias.fasta")
                write_fasta(amb_seqs, workdir / "ambientales.fasta")
                duplicados = set(ref_seqs) & set(amb_seqs)
                if duplicados:
                    ejemplos = sorted(duplicados)[:3]
                    if politica_dup == "Detener y avisar":
                        st.error(f"Hay {len(duplicados)} IDs repetidos entre referencias y ambientales "
                                 f"(p. ej. {ejemplos}). Los IDs deben ser únicos. Corrige los archivos "
                                 f"o elige otra opción en 'IDs duplicados' de la barra lateral.")
                        st.stop()
                    elif politica_dup.startswith("Renombrar"):
                        amb_seqs = {(k + "_amb" if k in duplicados else k): v
                                    for k, v in amb_seqs.items()}
                        write_fasta(amb_seqs, workdir / "ambientales.fasta")
                        st.warning(f"⚠️ {len(duplicados)} IDs duplicados renombrados en ambientales "
                                   f"con sufijo '_amb' (p. ej. {ejemplos}). Se conservan en ambos lados.")
                    else:  # Eliminarlos de ambientales
                        for k in duplicados:
                            amb_seqs.pop(k, None)
                        write_fasta(amb_seqs, workdir / "ambientales.fasta")
                        st.warning(f"⚠️ Se eliminaron {len(duplicados)} secuencias de ambientales "
                                   f"por ID duplicado (p. ej. {ejemplos}).")
                todos = {**ref_seqs, **amb_seqs}
                write_fasta(todos, workdir / "todo_junto.fasta")
                st.write(f"Referencias: **{len(ref_seqs)}** · Ambientales: **{len(amb_seqs)}** "
                         f"· Total: **{len(todos)}**")
            else:
                todos = parse_fasta(up_amb.getvalue())
                if len(todos) < 4:
                    st.error("Se necesitan al menos 4 secuencias para construir un árbol.")
                    st.stop()
                write_fasta(todos, workdir / "todo_junto.fasta")
                st.write(f"Secuencias: **{len(todos)}**")
            estado.update(label="1️⃣ Archivos preparados ✔", state="complete")

        # --- 2. MAFFT ------------------------------------------------------
        with st.status("2️⃣ Alineando con MAFFT (--auto)…", expanded=True) as estado:
            if not run_mafft(bin_mafft, "todo_junto.fasta", "todo_alineado.fasta",
                             workdir, log_box, log):
                st.error("MAFFT falló. Revisa el registro.")
                st.stop()
            estado.update(label="2️⃣ Alineamiento completado ✔", state="complete")

        alineados = parse_fasta(workdir / "todo_alineado.fasta")
        conteo = Counter(len(s) for s in alineados.values())
        with st.expander("📏 Distribución de longitudes del alineamiento"):
            st.table({"Longitud": list(conteo.keys()), "Nº secuencias": list(conteo.values())})

        # --- 3. Separar y limpiar ------------------------------------------
        with st.status("3️⃣ Separando referencias/ambientales y limpiando caracteres…") as estado:
            if pipeline_completo:
                ref_aln = {k: v for k, v in alineados.items() if k in ref_seqs}
                amb_aln = {k: v for k, v in alineados.items() if k in amb_seqs}
            else:
                ref_aln, amb_aln = alineados, {}
            write_fasta(ref_aln, workdir / "ref_alineadas.fasta")
            if amb_aln:
                write_fasta(amb_aln, workdir / "amb_alineadas.fasta")
                limpiar_caracteres(workdir / "amb_alineadas.fasta")
            limpiar_caracteres(workdir / "ref_alineadas.fasta")
            estado.update(label="3️⃣ Archivos listos para RAxML ✔", state="complete")

        # --- 4. Árbol (IQ-TREE 2 o RAxML) ------------------------------------
        # Nota: en modo pipeline completo, `usa_iqtree` siempre es False
        # (el sidebar fuerza RAxML porque taxit/pplacer leen RAxML_info).
        if usa_iqtree:
            with st.status(f"4️⃣ IQ-TREE 2 (-m {modelo_iq}, -B {n_boot_iq})… puede tardar",
                           expanded=True) as estado:
                cmd_iq = preparar_iqtree(bin_iqtree, modelo_iq, "ref_alineadas.fasta", "backbone",
                                         n_boot_iq, alrt_iq, semilla_iq)
                ok, _ = run_cmd(cmd_iq, workdir, log_box, log,
                                "IQ-TREE 2: ModelFinder + mejor árbol + UFBoot")
                if not ok or not (workdir / "backbone.treefile").exists():
                    st.error("IQ-TREE falló. Revisa el registro (¿formato del alineamiento, ejecutable correcto?).")
                    st.stop()
                estado.update(label="4️⃣ IQ-TREE 2 completado ✔", state="complete")

            arbol_backbone = (workdir / "backbone.treefile").read_text().strip()
            salidas["todo_alineado.fasta"] = (workdir / "todo_alineado.fasta").read_bytes()
            salidas["backbone.treefile"] = arbol_backbone.encode()
            salidas["backbone.iqtree"] = (workdir / "backbone.iqtree").read_bytes()
        else:
            with st.status(f"4️⃣ RAxML (-m {modelo}, -N {n_boot}, -f a)… puede tardar",
                           expanded=True) as estado:
                cmd_raxml = preparar_raxml(bin_raxml, modelo, "ref_alineadas.fasta", "backbone",
                                           semilla_p, semilla_x, n_boot, hilos)
                ok, _ = run_cmd(cmd_raxml, workdir, log_box, log,
                                "RAxML: búsqueda del mejor árbol + bootstrap")
                if not ok or not (workdir / "RAxML_bipartitions.backbone").exists():
                    st.error("RAxML falló. Revisa el registro (¿formato del alineamiento, ejecutable correcto?).")
                    st.stop()
                estado.update(label="4️⃣ RAxML completado ✔", state="complete")

            info = limpiar_info_raxml(workdir, "backbone")
            arbol_backbone = (workdir / "RAxML_bipartitions.backbone").read_text().strip()
            salidas["todo_alineado.fasta"] = (workdir / "todo_alineado.fasta").read_bytes()
            salidas["RAxML_bipartitions.backbone"] = arbol_backbone.encode()
            salidas["RAxML_info.backbone"] = info.encode()

        # --- 5-7. taxit / pplacer / guppy (solo pipeline completo) ----------
        arbol_final_nwk = None
        if pipeline_completo:
            with st.status("5️⃣ Creando reference package (taxit)…", expanded=True) as estado:
                ok, _ = run_cmd(
                    [bin_taxit, "create", "-l", locus, "-P", nombre_refpkg,
                     "--aln-fasta", "ref_alineadas.fasta",
                     "--tree-stats", "RAxML_info_clean.backbone",
                     "--tree-file", "RAxML_bipartitions.backbone"],
                    workdir, log_box, log, "taxit create: paquete de referencia")
                if not ok or not (workdir / nombre_refpkg).exists():
                    st.error("taxit falló. Revisa el registro.")
                    st.stop()
                estado.update(label="5️⃣ Refpkg creado ✔", state="complete")

            with st.status("6️⃣ Colocando secuencias (pplacer)…", expanded=True) as estado:
                ok, _ = run_cmd(
                    [bin_pplacer, "-c", nombre_refpkg, "-j", str(int(hilos)),
                     "-o", "resultado.jplace", "amb_alineadas.fasta"],
                    workdir, log_box, log, "pplacer: colocación filogenética")
                if not ok or not (workdir / "resultado.jplace").exists():
                    st.error("pplacer falló. Revisa el registro.")
                    st.stop()
                estado.update(label="6️⃣ pplacer completado ✔", state="complete")

            with st.status("7️⃣ Generando árbol final y EDPL (guppy)…", expanded=True) as estado:
                ok, _ = run_cmd([bin_guppy, "tog", "-o", "arbol_final", "resultado.jplace"],
                                workdir, log_box, log, "guppy tog: árbol con secuencias colocadas")
                candidatos = list(workdir.glob("arbol_final*"))
                arbol_path = next((p for p in candidatos if p.is_file()), None)
                if not ok or arbol_path is None:
                    st.error("guppy tog falló. Revisa el registro.")
                    st.stop()
                arbol_final_nwk = arbol_path.read_text().strip()
                salidas["arbol_final.nwk"] = arbol_final_nwk.encode()
                salidas["resultado.jplace"] = (workdir / "resultado.jplace").read_bytes()
                salidas[f"{nombre_refpkg}.zip"] = zip_carpeta(workdir / nombre_refpkg)

                ok2, _ = run_cmd([bin_guppy, "edpl", "-o", "edpl.csv", "resultado.jplace"],
                                 workdir, log_box, log, "guppy edpl: distancias EDPL")
                if ok2 and (workdir / "edpl.csv").exists():
                    salidas["edpl.csv"] = (workdir / "edpl.csv").read_bytes()
                estado.update(label="7️⃣ guppy completado ✔", state="complete")

        st.session_state.update({
            "salidas": salidas, "arbol_backbone": arbol_backbone,
            "arbol_final": arbol_final_nwk, "log": "".join(log),
            "modo_resultado": modo, "motor_resultado": motor,
        })
        st.success("🎉 ¡Análisis completado!")

# ---------------------------------------------------------------------------
# Resultados (persisten entre reruns gracias a session_state)
# ---------------------------------------------------------------------------
if "salidas" in st.session_state:
    st.header("📊 Resultados")

    motor_usado = st.session_state.get("motor_resultado", "RAxML")
    titulo = ("Árbol MLSA concatenado (particionado, " + motor_usado + ")"
              if st.session_state.get("modo_resultado", "").startswith("Multigen")
              else "Árbol backbone (" + motor_usado + ")")
    st.subheader(titulo)
    dibujar_arbol(st.session_state["arbol_backbone"], titulo)

    if st.session_state.get("arbol_final"):
        st.subheader("Árbol final con secuencias colocadas (guppy tog)")
        dibujar_arbol(st.session_state["arbol_final"], "Árbol final pplacer")

    st.subheader("⬇️ Descargas")
    etiquetas = {
        "todo_alineado.fasta": "Alineamiento MAFFT",
        "concatenado.fasta": "Alineamiento concatenado (MLSA)",
        "particiones.txt": "Archivo de particiones (-q / -p)",
        "alineamientos_por_gen.zip": "Alineamientos por gen (zip)",
        "RAxML_bipartitions.backbone": "Árbol backbone RAxML (Newick con bootstrap)",
        "RAxML_bipartitions.mlsa": "Árbol MLSA RAxML (Newick con bootstrap)",
        "RAxML_info.backbone": "RAxML info",
        "RAxML_info.mlsa": "RAxML info",
        "backbone.treefile": "Árbol backbone IQ-TREE (Newick con UFBoot/SH-aLRT)",
        "backbone.iqtree": "Reporte IQ-TREE (modelo elegido, likelihood)",
        "mlsa.treefile": "Árbol MLSA IQ-TREE (Newick con UFBoot/SH-aLRT)",
        "mlsa.iqtree": "Reporte IQ-TREE (modelo elegido, likelihood)",
        "arbol_final.nwk": "Árbol final (Newick)",
        "resultado.jplace": "Archivo jplace",
        "edpl.csv": "EDPL (csv)",
    }
    cols = st.columns(3)
    for i, (fname, data) in enumerate(st.session_state["salidas"].items()):
        with cols[i % 3]:
            st.download_button(
                label=etiquetas.get(fname, fname),
                data=data,
                file_name=fname,
                key=f"dl_{fname}",
            )

    with st.expander("📜 Registro completo de la ejecución"):
        st.code(st.session_state["log"], language="bash")
        st.download_button("Descargar log", st.session_state["log"],
                           file_name="registro_pipeline.log")
