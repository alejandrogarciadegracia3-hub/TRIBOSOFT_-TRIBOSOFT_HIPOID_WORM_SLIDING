import ast, os, re, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(AQUI, "..", "TRIBOCONTATO_HIPOIDE.py"), encoding="utf-8").read()
t = ast.parse(src); L = src.split("\n")
def troca(s, a, b, n=1):
    assert s.count(a) == n, (a[:60], s.count(a)); return s.replace(a, b)
# capa: constantes vem de arquivo, funcao do Tk sai
for n in t.body:
    if getattr(n, "name", "") == "capa_interface": cap = (n.lineno, n.end_lineno)
    if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") in ("CAPA_NOME", "CAPA_CEU", "CAPA_JPG_B64"): L[n.lineno - 1] = ""
for i in range(cap[0] - 1, cap[1]): L[i] = ""
s = "\n".join(L)
s = troca(s, "    import tkinter as tk\n", "    import tribo_tk as tk\n", 2)
s = troca(s, '''        host = tk.Frame(body, bg=BG)
        cv = tk.Canvas(host, bg=BG, highlightthickness=0)
        sb = tk.Scrollbar(host, orient="vertical", command=cv.yview, width=int(16 * ESC))
        cv.configure(yscrollcommand=sb.set); sb.pack(side="right", fill="y"); cv.pack(side="left", fill="both", expand=True)
        inn = tk.Frame(cv, bg=BG); jn = cv.create_window((0, 0), window=inn, anchor="nw")
        inn.bind("<Configure>", lambda e: cv.configure(scrollregion=cv.bbox("all")))
        cv.bind("<Configure>", lambda e: cv.itemconfigure(jn, width=e.width))
''', '''        host = tk.Frame(body, bg=BG)
        cv = tk.Rolavel(host, bg=BG)
        sb = tk.Scrollbar(host, orient="vertical", width=int(16 * ESC))
        sb.pack(side="right", fill="y"); cv.pack(side="left", fill="both", expand=True)
        inn = cv.inner
''')
s = troca(s, "SIGMA_FLEXAO_1E6 = 870e6", '''from tribo_capa import CAPA_NOME, CAPA_JPG_B64


def capa_interface(root, abrir):
    from tribo_app import monta_capa
    def entra():
        root.k.remove_widget(fr); abrir()
    fr = monta_capa(entra); root.k.add_widget(fr); return fr


SIGMA_FLEXAO_1E6 = 870e6''')
open(os.path.join(AQUI, "tribo_android.py"), "w", encoding="utf-8").write(s)
print("gerado: tribo_android.py")
