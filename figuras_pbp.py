# -*- coding: utf-8 -*-
"""
figuras_pbp.py
Genera una figura por PBP (PBP1A, PBP2, PBP3) comparando el mejor modo (modo 1)
de amoxicilina y carvacrol: panel A = amoxicilina, panel B = carvacrol, con la
misma orientación en ambos paneles.

En cada panel se muestran:
  - la proteína en cartoon (color distinto por PBP)
  - los residuos a <= 4 Å del ligando en sticks (carbonos amarillos) y etiquetados
  - la serina catalítica siempre visible (carbonos rojos), aunque no esté a <= 4 Å
  - los contactos polares (posibles puentes de hidrógeno, <= 3.5 Å) como líneas punteadas

Además escribe figuras/interacciones_docking.tsv, que separa los contactos por
proximidad (<= 4 Å) de los contactos polares, e incluye la distancia mínima a la Ser.

Uso (desde ~/docking, con el entorno donde tienes PyMOL):
    pymol -cq figuras_pbp.py
Requiere Pillow para unir los paneles (pip install pillow). Si no está,
igual se guardan los paneles por separado en figuras/paneles/.
"""
import os
import numpy as np
from pymol import cmd, util

# ----------------------------------------------------------------- configuración
BASE = os.path.expanduser("~/docking")
PREP = os.path.join(BASE, "prepared")
RES = os.path.join(BASE, "results")
OUT = os.path.join(BASE, "figuras")
PANELES = os.path.join(OUT, "paneles")
os.makedirs(PANELES, exist_ok=True)

PBPS = {
    "pbp1": {"nombre": "PBP1A", "ser": 368, "color": [0.62, 0.74, 0.88]},
    "pbp2": {"nombre": "PBP2",  "ser": 311, "color": [0.58, 0.76, 0.62]},
    "pbp3": {"nombre": "PBP3",  "ser": 327, "color": [0.74, 0.69, 0.87]},
}
LIGANDOS = {
    "amoxicilina": {"nombre": "Amoxicilina", "color": "magenta"},
    "carvacrol":   {"nombre": "Carvacrol",   "color": "orange"},
}

CORTE_CONTACTO = 4.0     # Å, residuos por proximidad
CORTE_POLAR = 3.5        # Å, contactos polares (donador-aceptor)
ANCHO, ALTO, DPI = 2000, 1600, 300
SUPERFICIE = False       # True = superficie transparente del bolsillo (como tu figura original)

# --- legibilidad (ajusta estos si algo sigue tapando o las etiquetas no se leen)
TAM_ETIQUETA = -2.0      # tamaño de etiquetas en Å (más negativo = más grande)
ZONA_CARTOON = 14.0      # solo se dibuja el cartoon a <= esta distancia (Å) de los ligandos
GROSOR_CORTE = 22.0      # grosor (Å) de la "rebanada" visible; quita lo que queda delante/detrás
TRANSP_CARTOON = 0.55    # 0 = opaco, 1 = invisible

# Si quieres fijar tú la orientación: abre el complejo en PyMOL, gíralo como te
# guste, escribe get_view y pega aquí la tupla de 18 números. None = automática.
VISTAS = {"pbp1": None, "pbp2": None, "pbp3": None}


# ----------------------------------------------------------------- utilidades
def afinidad(ruta):
    """Afinidad del modo 1 (primera línea REMARK VINA RESULT)."""
    with open(ruta) as f:
        for linea in f:
            if linea.startswith("REMARK VINA RESULT"):
                return float(linea.split()[3])
    return None


def fmt_afinidad(a):
    return "" if a is None else f"{a:.2f}".replace(".", ",").replace("-", "\u2212") + " kcal/mol"


def sel_residuo(obj, resi, chain):
    s = f"{obj} and resi {resi}"
    return s + (f" and chain {chain}" if chain.strip() else "")


def dist_min(sel_a, sel_b):
    a, b = cmd.get_coords(sel_a), cmd.get_coords(sel_b)
    if a is None or b is None:
        return None
    return float(np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)))


def analizar(lig, rec, ser):
    """Devuelve filas de la tabla: contactos <= 4 Å, contactos polares y la Ser."""
    lig_h = f"{lig} and not hydro"
    cerca = f"byres ({rec} and not hydro) within {CORTE_CONTACTO} of ({lig_h})"
    residuos = []
    cmd.iterate(f"({cerca}) and name CA", "residuos.append((resi, resn, chain))",
                space={"residuos": residuos})

    # contactos polares: pares donador/aceptor ligando-proteína
    polares = {}
    pares = cmd.find_pairs(f"{lig} and (donor or acceptor)",
                           f"{rec} and (donor or acceptor)",
                           cutoff=CORTE_POLAR, mode=1)
    for (m1, i1), (m2, i2) in pares:
        info = []
        cmd.iterate(f"{m2} and index {i2}", "info.append((resi, chain, name))",
                    space={"info": info})
        nl = []
        cmd.iterate(f"{m1} and index {i1}", "nl.append(name)", space={"nl": nl})
        d = cmd.get_distance(f"{m1} and index {i1}", f"{m2} and index {i2}")
        resi, chain, nombre = info[0]
        polares.setdefault((resi, chain), []).append(f"{nl[0]}-{nombre} {d:.1f} Å")

    filas = []
    for resi, resn, chain in residuos:
        d = dist_min(f"{sel_residuo(rec, resi, chain)} and not hydro", lig_h)
        filas.append([f"{resn.capitalize()}{resi}", f"{d:.1f}",
                      "sí" if (resi, chain) in polares else "no",
                      "; ".join(polares.get((resi, chain), []))])

    d_ser = dist_min(f"{rec} and resi {ser} and not hydro", lig_h)
    d_og = dist_min(f"{rec} and resi {ser} and name OG", lig_h)
    return filas, d_ser, d_og


def componer(rutas, titulos, salida):
    try:
        from PIL import Image, ImageDraw, ImageFont
    except ImportError:
        print("Pillow no está instalado: solo se guardaron los paneles sueltos.")
        return

    def fuente(tam, negrita=False):
        for n in (["DejaVuSans-Bold.ttf"] if negrita else ["DejaVuSans.ttf"]):
            try:
                return ImageFont.truetype(n, tam)
            except OSError:
                pass
        return ImageFont.load_default()

    imgs = [Image.open(r).convert("RGB") for r in rutas]
    w, h = imgs[0].size
    margen, cabecera = 60, 170
    lienzo = Image.new("RGB", (2 * w + 3 * margen, h + cabecera + margen), "white")
    d = ImageDraw.Draw(lienzo)
    f_letra, f_texto = fuente(90, True), fuente(70)
    for i, (im, t) in enumerate(zip(imgs, titulos)):
        x = margen + i * (w + margen)
        lienzo.paste(im, (x, cabecera))
        d.rectangle([x, cabecera, x + w - 1, cabecera + h - 1], outline="black", width=3)
        d.text((x, cabecera - 35), "AB"[i], font=f_letra, fill="black", anchor="ls")
        d.text((x + 100, cabecera - 35), t, font=f_texto, fill="black", anchor="ls")
    lienzo.save(salida, dpi=(DPI, DPI))
    print("Figura guardada:", salida)


# ----------------------------------------------------------------- estilo global
def estilo():
    cmd.bg_color("white")
    for k, v in {"ray_opaque_background": 1, "antialias": 2, "ray_shadows": 0,
                 "depth_cue": 0, "ray_trace_fog": 0,
                 "cartoon_transparency": TRANSP_CARTOON,
                 "stick_radius": 0.18, "dash_color": "black", "dash_gap": 0.3,
                 "dash_radius": 0.07, "label_font_id": 7, "label_size": TAM_ETIQUETA,
                 "label_color": "black", "float_labels": 1,
                 "label_position": (0, 0, 3), "transparency": 0.75,
                 "orthoscopic": 1}.items():
        cmd.set(k, v)
    # contorno blanco alrededor del texto (si tu versión de PyMOL lo permite)
    try:
        cmd.set("label_outline_color", "white")
    except Exception:
        pass


# ----------------------------------------------------------------- principal
tabla = [["proteína", "ligando", "afinidad (kcal/mol)", "residuo",
          "dist. mínima (Å)", "contacto polar <= 3.5 Å", "átomos (lig-prot) y distancia"]]
resumen_ser = []

for p, info in PBPS.items():
    cmd.reinitialize()
    estilo()
    ser = info["ser"]
    cmd.load(os.path.join(PREP, f"{p}_arreglada.pdb"), "rec")
    cmd.remove("rec and (resn HOH or hetatm)")
    cmd.set_color(f"col_{p}", info["color"])

    afin = {}
    for l in LIGANDOS:
        ruta = os.path.join(RES, f"{p}_{l}.pdbqt")
        afin[l] = afinidad(ruta)
        cmd.load(ruta, f"pose_{l}")
        cmd.create(f"lig_{l}", f"pose_{l}", 1, 1)   # solo el modo 1
        cmd.delete(f"pose_{l}")

    cmd.hide("everything")
    # solo el entorno del sitio activo: lo lejano no se dibuja y no tapa
    cmd.show("cartoon", f"byres rec within {ZONA_CARTOON} of lig_*")
    cmd.color(f"col_{p}", "rec")

    # misma orientación para los dos ligandos
    foco = f"lig_* or (rec and resi {ser})"
    if VISTAS[p]:
        cmd.set_view(VISTAS[p])
    else:
        cmd.orient(foco)
        cmd.zoom(foco, 5)
    # rebanada centrada en los ligandos: se elimina lo que queda delante de ellos
    cmd.clip("slab", GROSOR_CORTE, foco)
    vista = cmd.get_view()

    rutas, titulos = [], []
    for l, linfo in LIGANDOS.items():
        lig = f"lig_{l}"
        cmd.hide("sticks")
        cmd.hide("surface")
        cmd.hide("labels")
        cmd.delete("pol_*")
        cmd.delete("bolsillo")
        for otro in LIGANDOS:
            cmd.disable(f"lig_{otro}")
        cmd.enable(lig)

        cerca = f"byres (rec and not hydro) within {CORTE_CONTACTO} of ({lig} and not hydro)"
        cmd.select("cont", cerca)
        cmd.select("serc", f"rec and resi {ser}")

        # residuos de contacto y serina catalítica
        cmd.show("sticks", "(cont or serc) and (sidechain or name CA) and not hydro")
        cmd.color("yellow", "cont and elem C")
        cmd.color("red", "serc and elem C")
        util.cnc("cont or serc")

        # ligando
        cmd.show("sticks", f"{lig} and not hydro")
        cmd.set("stick_radius", 0.28, lig)
        cmd.color(linfo["color"], f"{lig} and elem C")
        util.cnc(lig)

        # contactos polares
        cmd.distance(f"pol_{l}", lig, "rec", CORTE_POLAR, mode=2)
        cmd.hide("labels", f"pol_{l}")

        # etiquetas de residuos (p. ej. Ser368)
        # sobre el CB (o el CA en glicinas), más cerca de la cadena lateral visible
        punto = "(name CB or (resn GLY and name CA))"
        cmd.label(f"(cont or serc) and {punto}", "resn.capitalize() + resi")
        cmd.set("label_color", "red", f"serc and {punto}")

        if SUPERFICIE:
            cmd.create("bolsillo", f"byres rec within 8 of lig_*")
            cmd.show("surface", "bolsillo")
            cmd.color(f"col_{p}", "bolsillo")

        cmd.set_view(vista)
        panel = os.path.join(PANELES, f"{info['nombre']}_{l}.png")
        cmd.png(panel, width=ANCHO, height=ALTO, dpi=DPI, ray=1)
        rutas.append(panel)
        titulos.append(f"{linfo['nombre']} ({fmt_afinidad(afin[l])})")

        # tabla
        filas, d_ser, d_og = analizar(lig, "rec", ser)
        for f in filas:
            tabla.append([info["nombre"], linfo["nombre"], f"{afin[l]:.3f}"] + f)
        resumen_ser.append([info["nombre"], linfo["nombre"], f"Ser{ser}",
                            f"{d_ser:.1f}" if d_ser else "NA",
                            f"{d_og:.1f}" if d_og else "NA"])

    cmd.save(os.path.join(OUT, f"sesion_{info['nombre']}.pse"))   # para retocar a mano
    componer(rutas, titulos, os.path.join(OUT, f"figura_{info['nombre']}.png"))

with open(os.path.join(OUT, "interacciones_docking.tsv"), "w", encoding="utf-8") as f:
    for fila in tabla:
        f.write("\t".join(fila) + "\n")
    f.write("\nproteína\tligando\tserina\tdist. mínima a la Ser (Å)\tdist. mínima a OG (Å)\n")
    for fila in resumen_ser:
        f.write("\t".join(fila) + "\n")
print("Tabla guardada:", os.path.join(OUT, "interacciones_docking.tsv"))
