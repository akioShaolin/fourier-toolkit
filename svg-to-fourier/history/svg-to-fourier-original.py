import re
import xml.etree.ElementTree as ET
import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
from svgpathtools import parse_path, svg2paths2

# ================= CONFIGURAÇÕES =================
ARQUIVO_SVG = "./galeria/galeria8.svg"
N_CIRCULOS = 120
N_PONTOS = 10000
# =================================================


def extrair_caminhos_com_posicao(arquivo):
  # Tenta primeiro com svg2paths2 padrão
  paths, attributes, _ = svg2paths2(arquivo)

  # Se ainda vierem empilhados ou vazios, lê o XML para resolver <use> e <g transform>
  tree = ET.parse(arquivo)
  root = tree.getroot()
  ns = {"svg": "http://w3.org"}

  # Mapeia definições (<defs> ou <symbol> ou <path id="...">)
  defs = {}
  for elem in root.iter():
    elem_id = elem.attrib.get("id")
    if elem_id and "d" in elem.attrib:
      defs["#" + elem_id] = elem.attrib["d"]

  caminhos_finais = []

  def percorrer(elemento, dx=0.0, dy=0.0, sx=1.0, sy=1.0):
    # Lê transform="translate(x, y)" ou matrix(...)
    transf = elemento.attrib.get("transform", "")
    m_trans = re.search(r"translate\(\s*([-\d.]+)[,\s]*([-\d.]*)\s*\)", transf)
    if m_trans:
      dx += float(m_trans.group(1)) * sx
      if m_trans.group(2):
        dy += float(m_trans.group(2)) * sy

    m_scale = re.search(r"scale\(\s*([-\d.]+)[,\s]*([-\d.]*)\s*\)", transf)
    if m_scale:
      sx *= float(m_scale.group(1))
      sy *= float(m_scale.group(2)) if m_scale.group(2) else sx

    # Lê atributos x e y diretos (comuns em <use> ou <svg>)
    dx += float(elemento.attrib.get("x", 0)) * sx
    dy += float(elemento.attrib.get("y", 0)) * sy

    tag = elemento.tag.split("}")[-1]

    if tag == "path" and "d" in elemento.attrib:
      p = parse_path(elemento.attrib["d"])
      p = p.scaled(sx, sy).translated(complex(dx, dy))
      caminhos_finais.append(p)
    elif tag == "use":
      href = elemento.attrib.get("{http://w3.org}href") or elemento.attrib.get(
          "href"
      )
      if href in defs:
        p = parse_path(defs[href])
        p = p.scaled(sx, sy).translated(complex(dx, dy))
        caminhos_finais.append(p)

    for filho in elemento:
      percorrer(filho, dx, dy, sx, sy)

  percorrer(root)
  return caminhos_finais if caminhos_finais else paths


# 1. Ler caminhos aplicando posicionamentos X/Y e <use>
paths = extrair_caminhos_com_posicao(ARQUIVO_SVG)

if not paths:
  raise RuntimeError("Nenhum caminho vetorial encontrado no SVG.")

todos_subcaminhos = []
for p in paths:
  todos_subcaminhos.extend(p.continuous_subpaths())

# Ordena da esquerda para a direita
todos_subcaminhos.sort(key=lambda sc: sc.point(0).real)

# Distribui os pontos proporcionalmente ao tamanho de cada traço
comprimentos = [sc.length() for sc in todos_subcaminhos]
total_comp = sum(comprimentos)

pontos_lista = []
for sc, comp in zip(todos_subcaminhos, comprimentos):
  if comp == 0:
    continue
  n_pts = max(15, int(N_PONTOS * (comp / total_comp)))
  t_local = np.linspace(0, 1, n_pts, endpoint=False)
  pontos_lista.extend([sc.point(t) for t in t_local])

pontos = np.array(pontos_lista)

# Centralizar o conjunto todo na origem e inverter eixo Y
pontos = pontos - np.mean(pontos)
pontos = pontos.real - 1j * pontos.imag

# 2. Calcular a Transformada Discreta de Fourier usando o tamanho real do array
total_pontos = len(pontos)
fft_vals = np.fft.fft(pontos) / total_pontos
freqs = np.fft.fftfreq(total_pontos, d=1 / total_pontos).astype(int)

coeficientes = []
for f, c in zip(freqs, fft_vals):
  if abs(f) <= N_CIRCULOS:
    coeficientes.append((f, c))

coeficientes.sort(key=lambda item: abs(item[1]), reverse=True)

# 3. Gerar e salvar a equação paramétrica em um arquivo .txt
eq_x, eq_y = [], []
for n, c in coeficientes:
  a, b = c.real, c.imag
  if abs(a) < 1e-4 and abs(b) < 1e-4:
    continue

  if n == 0:
    eq_x.append(f"{a:.4f}")
    eq_y.append(f"{b:.4f}")
  else:
    eq_x.append(f"({a:.4f}\\cos({n}\\cdot 2\\pi t) - {b:.4f}\\sin({n}\\cdot 2\\pi t))")
    eq_y.append(f"({a:.4f}\\sin({n}\\cdot 2\\pi t) + {b:.4f}\\cos({n}\\cdot 2\\pi t))")

equacao_completa = f"({' + '.join(eq_x)}, {' + '.join(eq_y)})"

with open("equacao_fourier.txt", "w", encoding="utf-8") as arquivo:
  arquivo.write(equacao_completa)

print("Equação salva com sucesso em 'equacao_fourier.txt'!")

# 4. Configurar e rodar a animação
fig, ax = plt.subplots(figsize=(9, 4))
ax.set_aspect("equal")
limite_x = np.max(np.abs(pontos.real)) * 1.2
limite_y = np.max(np.abs(pontos.imag)) * 1.5
ax.set_xlim(-limite_x, limite_x)
ax.set_ylim(-limite_y, limite_y)
ax.axis("off")

(linha_desenho,) = ax.plot([], [], "b-", lw=2)
(linha_vetores,) = ax.plot([], [], "k-", lw=0.8, alpha=0.6)
circulos_patches = [
    plt.Circle((0, 0), abs(c), fill=False, color="gray", alpha=0.3, lw=0.8)
    for _, c in coeficientes
]
for patch in circulos_patches:
  ax.add_patch(patch)

traco_x, traco_y = [], []


def atualizar(frame):
  t = frame / 300.0
  x_atual, y_atual = 0.0, 0.0
  vx, vy = [0.0], [0.0]

  for idx, (n, c) in enumerate(coeficientes):
    circulos_patches[idx].center = (x_atual, y_atual)
    angulo = 2 * np.pi * n * t
    vetor = c * np.exp(1j * angulo)
    x_atual += vetor.real
    y_atual += vetor.imag
    vx.append(x_atual)
    vy.append(y_atual)

  traco_x.append(x_atual)
  traco_y.append(y_atual)

  linha_vetores.set_data(vx, vy)
  linha_desenho.set_data(traco_x, traco_y)
  return [linha_desenho, linha_vetores] + circulos_patches


ani = animation.FuncAnimation(fig, atualizar, frames=300, interval=20, blit=True)
plt.show()