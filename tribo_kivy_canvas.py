# -*- coding: utf-8 -*-
"""Canvas do Kivy com a interface do Canvas do Tkinter, para as funcoes de desenho do nucleo."""
from kivy.uix.widget import Widget
from kivy.graphics import Color, Line, Rectangle, Ellipse, Mesh, PushMatrix, PopMatrix, Rotate
from kivy.graphics.tesselator import Tesselator, WINDING_ODD, TYPE_POLYGONS
from kivy.core.text import Label as CoreLabel
from kivy.clock import Clock
from kivy.parser import parse_color
from tribo_canvas import CanvasLivre, px_fonte

BRANCO = (1.0, 1.0, 1.0, 1.0)


def cor_kivy(v, padrao=None):
    if not v: return padrao
    try: return tuple(parse_color(v))
    except Exception: return BRANCO


def rotulo(op, px, neg, larg):
    kw = dict(text=str(op), font_size=px, bold=neg)
    if larg: kw["text_size"] = (larg, None)
    r = CoreLabel(**kw); r.refresh(); return r


def medir(t, px, neg, larg):
    return rotulo(t, px, neg, larg).texture.size


class CanvasKivy(Widget):
    def __init__(s, largura=None, altura=None, bg=None, **kw):
        if largura is not None: kw.update(size_hint=(None, None), size=(largura, altura))
        Widget.__init__(s, **kw)
        s.livre = CanvasLivre(int(s.width), int(s.height), medir, bg)
        s.gatilho = Clock.create_trigger(s.pinta, -1)
        s.bind(pos=s.gatilho, size=s.ajusta)

    def ajusta(s, *a):
        s.livre.w, s.livre.h = int(s.width), int(s.height); s.gatilho()

    def __getitem__(s, k): return s.livre[k]
    def cget(s, k): return s.livre[k]

    def configure(s, **kw):
        if "width" in kw: s.width = float(kw["width"]); s.size_hint_x = None
        if "height" in kw: s.height = float(kw["height"]); s.size_hint_y = None
        s.livre.configure(**{k: v for k, v in kw.items() if k == "bg"}); s.gatilho()
    config = configure

    def pinta(s, *a):
        s.canvas.clear()
        L = s.livre; ox, oy = s.x, s.y + s.height
        with s.canvas:
            if L.bg:
                Color(*cor_kivy(L.bg)); Rectangle(pos=s.pos, size=s.size)
            for i in L.itens:
                try: s.item(i, L, ox, oy)
                except Exception: pass

    def item(s, i, L, ox, oy):
        t, c, op = i["tipo"], i["c"], i["op"]
        pts = []
        for k in range(0, len(c) - 1, 2): pts += [ox + c[k], oy - c[k + 1]]
        w = float(op.get("width", 1) or 1); dash = op.get("dash")
        dk = {}
        if dash:
            d = dash if isinstance(dash, (tuple, list)) else (4, 2)
            dk = dict(dash_length=float(d[0]), dash_offset=float(d[1] if len(d) > 1 else d[0]))
        if t == "line":
            Color(*cor_kivy(op.get("fill"), (0, 0, 0, 1))); Line(points=pts, width=w, cap="none", **dk)
        elif t in ("rectangle", "oval"):
            x0, x1 = min(pts[0], pts[2]), max(pts[0], pts[2]); y0, y1 = min(pts[1], pts[3]), max(pts[1], pts[3])
            f = cor_kivy(op.get("fill")); o = cor_kivy(op.get("outline"), (0, 0, 0, 1))
            if f:
                Color(*f); (Rectangle if t == "rectangle" else Ellipse)(pos=(x0, y0), size=(x1 - x0, y1 - y0))
            if o:
                Color(*o)
                if t == "rectangle": Line(rectangle=(x0, y0, x1 - x0, y1 - y0), width=w, **dk)
                else: Line(ellipse=(x0, y0, x1 - x0, y1 - y0), width=w, **dk)
        elif t == "polygon":
            f = cor_kivy(op.get("fill"), (0, 0, 0, 1)); o = cor_kivy(op.get("outline"))
            if f and len(pts) >= 6:
                tess = Tesselator(); tess.add_contour(pts); tess.tesselate(WINDING_ODD, TYPE_POLYGONS)
                Color(*f)
                for v, ind in tess.meshes: Mesh(vertices=v, indices=ind, mode="triangle_fan")
            if o: Color(*o); Line(points=pts, width=w, close=True, **dk)
        elif t == "text":
            px, neg = px_fonte(op.get("font")); larg = op.get("width")
            r = rotulo(op.get("text", ""), px, neg, float(larg) if larg else None); tx = r.texture; tw, th = tx.size
            a = op.get("anchor", "center"); X, Y = pts[0], pts[1]
            x0 = X - tw if "e" in a else (X if "w" in a else X - tw / 2)
            y0 = Y - th if "n" in a else (Y if "s" in a else Y - th / 2)
            ang = float(op.get("angle", 0) or 0)
            Color(*cor_kivy(op.get("fill"), (0, 0, 0, 1)))
            if ang: PushMatrix(); Rotate(angle=ang, origin=(X, Y))
            Rectangle(texture=tx, pos=(x0, y0), size=(tw, th))
            if ang: PopMatrix()


def _delega(nome):
    def f(s, *a, **k):
        r = getattr(s.livre, nome)(*a, **k); s.gatilho(); return r
    f.__name__ = nome; return f


for _n in ("create_line", "create_rectangle", "create_oval", "create_polygon", "create_text", "delete", "move", "coords", "itemconfigure",
           "itemconfig", "tag_lower", "tag_raise", "bbox", "update_idletasks"):
    setattr(CanvasKivy, _n, _delega(_n))
