# -*- coding: utf-8 -*-
"""Canvas independente de biblioteca grafica: guarda os itens desenhados com a mesma interface do Canvas do Tkinter."""


def _plano(a):
    r = []
    for v in a:
        if isinstance(v, (list, tuple)): r.extend(_plano(v))
        else: r.append(float(v))
    return r


def px_fonte(f):
    if not f: return 12.0, False
    if isinstance(f, str): f = f.split()
    nome = [x for x in f]
    tam = 12.0
    for x in nome[1:2]:
        try: tam = float(x)
        except (TypeError, ValueError): pass
    px = abs(tam) if tam < 0 else tam * 1.333
    return px, any(str(x).lower() == "bold" for x in nome[2:])


class CanvasLivre:
    def __init__(s, largura=100, altura=100, medidor=None, bg=None):
        s.w, s.h, s.bg = largura, altura, bg
        s.itens, s.n = [], 0
        s.medidor = medidor or (lambda t, px, neg, larg: (0.6 * px * max((len(l) for l in str(t).split("\n")), default=0), 1.2 * px * (str(t).count("\n") + 1)))

    def __getitem__(s, k): return {"width": s.w, "height": s.h}[k]
    def cget(s, k): return s[k]

    def configure(s, **kw):
        if "width" in kw: s.w = int(float(kw["width"]))
        if "height" in kw: s.h = int(float(kw["height"]))
        if "bg" in kw: s.bg = kw["bg"]
    config = configure

    def _novo(s, tipo, coords, op):
        s.n += 1; t = op.pop("tags", ())
        t = set([t] if isinstance(t, str) else t)
        it = dict(id=s.n, tipo=tipo, c=coords, op=op, tags=t); s.itens.append(it); return s.n

    def create_line(s, *c, **op): return s._novo("line", _plano(c), op)
    def create_rectangle(s, *c, **op): return s._novo("rectangle", _plano(c), op)
    def create_oval(s, *c, **op): return s._novo("oval", _plano(c), op)
    def create_polygon(s, *c, **op): return s._novo("polygon", _plano(c), op)
    def create_text(s, *c, **op): return s._novo("text", _plano(c)[:2], op)

    def _sel(s, a):
        if a == "all": return list(s.itens)
        if isinstance(a, int) or (isinstance(a, str) and a.isdigit()): return [i for i in s.itens if i["id"] == int(a)]
        return [i for i in s.itens if a in i["tags"]]

    def delete(s, *a):
        for x in a:
            ids = set(id(i) for i in s._sel(x)); s.itens = [i for i in s.itens if id(i) not in ids]

    def move(s, a, dx, dy):
        for i in s._sel(a):
            i["c"] = [v + (dx if k % 2 == 0 else dy) for k, v in enumerate(i["c"])]

    def coords(s, a, *c):
        it = s._sel(a)
        if not it: return []
        if c: it[0]["c"] = _plano(c)
        return list(it[0]["c"])

    def itemconfigure(s, a, **kw):
        for i in s._sel(a): i["op"].update(kw)
    itemconfig = itemconfigure

    def tag_lower(s, a, b=None):
        sel = s._sel(a); ids = set(id(i) for i in sel)
        rest = [i for i in s.itens if id(i) not in ids]
        if b is None: s.itens = sel + rest; return
        alvo = s._sel(b)
        pos = min((rest.index(i) for i in alvo if i in rest), default=0)
        s.itens = rest[:pos] + sel + rest[pos:]

    def tag_raise(s, a, b=None):
        sel = s._sel(a); ids = set(id(i) for i in sel)
        rest = [i for i in s.itens if id(i) not in ids]
        if b is None: s.itens = rest + sel; return
        alvo = s._sel(b)
        pos = max((rest.index(i) for i in alvo if i in rest), default=len(rest) - 1) + 1
        s.itens = rest[:pos] + sel + rest[pos:]

    def caixa_texto(s, i):
        op = i["op"]; px, neg = px_fonte(op.get("font")); larg = op.get("width")
        w, h = s.medidor(op.get("text", ""), px, neg, float(larg) if larg else None)
        x, y = i["c"]; a = op.get("anchor", "center")
        x0 = x - w if "e" in a else (x if "w" in a else x - w / 2)
        y0 = y - h if "s" in a else (y if "n" in a else y - h / 2)
        return x0, y0, x0 + w, y0 + h

    def bbox(s, *a):
        its = []
        for x in (a or ("all",)): its.extend(s._sel(x))
        xs, ys = [], []
        for i in its:
            if i["tipo"] == "text":
                b = s.caixa_texto(i); xs += [b[0], b[2]]; ys += [b[1], b[3]]
            else:
                xs += i["c"][0::2]; ys += i["c"][1::2]
        return (min(xs), min(ys), max(xs), max(ys)) if xs else None

    def bind(s, *a, **k): return None
    def tag_bind(s, *a, **k): return None
    def update_idletasks(s): return None
