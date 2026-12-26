# -*- coding: utf-8 -*-
"""Subconjunto do tkinter sobre o Kivy, para a interface do TRIBOCONTATO HIPOIDE rodar no Android sem ser reescrita."""
from kivy.app import App
from kivy.base import EventLoop
from kivy.clock import Clock
from kivy.core.window import Window
from kivy.uix.boxlayout import BoxLayout
from kivy.uix.floatlayout import FloatLayout
from kivy.uix.gridlayout import GridLayout
from kivy.uix.button import Button as KButton
from kivy.uix.label import Label as KLabel
from kivy.uix.scrollview import ScrollView
from kivy.uix.textinput import TextInput
from kivy.uix.spinner import Spinner
from kivy.uix.widget import Widget
from kivy.utils import get_color_from_hex
from tribo_kivy_canvas import CanvasKivy

END = "end"
MONO = "data/fonts/RobotoMono-Regular.ttf"


def cor(v, padrao=None):
    if not v: return padrao
    try: return tuple(get_color_from_hex(v))
    except Exception: return padrao or (1, 1, 1, 1)


def fonte(f):
    if not f: return 14.0, False, None
    px = abs(f[1]) if len(f) > 1 and f[1] < 0 else (f[1] * 1.333 if len(f) > 1 else 14.0)
    return float(px), "bold" in [str(x).lower() for x in f[2:]], (MONO if str(f[0]).lower() == "courier" else None)


class Var:
    def __init__(s, master=None, value=None):
        s.v = value; s.ouvintes = []
    def get(s): return s.v
    def set(s, v):
        s.v = v
        for f in list(s.ouvintes): f("", "", "write")
    def trace_add(s, modo, f): s.ouvintes.append(f)


class StringVar(Var):
    def __init__(s, master=None, value=""): Var.__init__(s, master, value)


class BooleanVar(Var):
    def __init__(s, master=None, value=False): Var.__init__(s, master, bool(value))


class Misc:
    classe = "Misc"

    def _base(s, master, k, **kw):
        s.master = master; s.k = k; s.kw = {}; s.pk = None; s.gd = None; s.vis = False; s.bindings = {}
        s.escala()
        return s

    def escala(s): pass

    def winfo_class(s): return s.classe
    def winfo_ismapped(s): return s.k.parent is not None
    def winfo_width(s): return int(s.k.width)
    def winfo_height(s): return int(s.k.height)
    def winfo_screenwidth(s): return int(Window.width)
    def winfo_screenheight(s): return int(Window.height)
    def winfo_children(s): return list(getattr(s, "filhos", []))
    def update(s): raiz_global().update()
    def update_idletasks(s): raiz_global().update()
    def after(s, ms, f=None, *a): return raiz_global().after(ms, f, *a)
    def after_cancel(s, i): return raiz_global().after_cancel(i)
    def focus_set(s): pass
    focus = focus_set
    def lift(s, *a): pass
    def lower(s, *a): pass
    def bind_all(s, *a, **k): pass
    def columnconfigure(s, *a, **k): pass
    def rowconfigure(s, *a, **k): pass

    def configure(s, cnf=None, **kw):
        if isinstance(cnf, dict): kw.update(cnf)
        s.kw.update(kw); s.aplica(kw)
    config = configure

    def cget(s, k):
        v = s.kw.get(k)
        if v is None and k in ("bg", "background"):
            m = s.master
            while m is not None and not (m.kw.get("bg") if hasattr(m, "kw") else None): m = getattr(m, "master", None)
            return m.kw.get("bg") if m is not None else "#000000"
        return v
    def __getitem__(s, k): return s.cget(k)
    def aplica(s, kw): pass

    def bind(s, ev, f=None, add=None):
        s.bindings[ev] = f
        if ev == "<Configure>" and f: s.k.bind(size=lambda *a: f(Ev(width=int(s.k.width), height=int(s.k.height), widget=s)))

    def destroy(s):
        m = s.master
        if m is not None and s in getattr(m, "filhos", []): m.filhos.remove(s)
        s.pack_forget(); s.grid_forget()
        if getattr(m, "itens", None) is not None: m.itens = [i for i in m.itens if i[0] is not s]

    def pack(s, **o):
        alvo = o.pop("in_", None) or s.master
        if s.pk is not None: s.pack_forget()
        s.pk = o; s.alvo = alvo; alvo.adiciona_pack(s, o)

    def pack_forget(s):
        if s.pk is not None: s.alvo.remove_pack(s); s.pk = None

    def grid(s, **o):
        alvo = o.pop("in_", None) or s.master
        s.gd = o; s.alvo = alvo; alvo.adiciona_grid(s, o)

    def grid_forget(s):
        if s.gd is not None: s.alvo.remove_grid(s); s.gd = None
    grid_remove = grid_forget


class Ev:
    def __init__(s, **kw): s.__dict__.update(kw); s.keysym = kw.get("keysym", "x"); s.x = kw.get("x", 0); s.y = kw.get("y", 0)


_RAIZ = []


def raiz_global(): return _RAIZ[0]


class Frame(Misc):
    classe = "Frame"

    def __init__(s, master=None, **kw):
        if master is None: master = raiz_global()
        s.kw = dict(kw); s.filhos = []; s.itens = []; s.modo = None; s.fixo = "height" in kw and kw["height"] is not None and int(kw["height"]) <= 4
        k = BoxLayout(orientation="vertical", size_hint=(None, None), padding=(kw.get("padx", 0), kw.get("pady", 0)))
        k.bind(minimum_height=s._alt, minimum_width=s._larg)
        s._base(master, k)
        s.aplica(kw)
        if hasattr(master, "filhos"): master.filhos.append(s)

    def _alt(s, i, v):
        if not s.fixo: s.k.height = v
    def _larg(s, i, v):
        if s.k.size_hint_x is None: s.k.width = v

    def aplica(s, kw):
        if "bg" in kw and kw["bg"]: s.pinta(kw["bg"])
        if s.fixo and "height" in kw: s.k.height = int(kw["height"])
        if "text" in kw and kw["text"] and not getattr(s, "tit", None):
            s.tit = KLabel(text=kw["text"], color=cor(kw.get("fg", "#e2e8f0")), size_hint_y=None, height=30); s.k.add_widget(s.tit, index=0)

    def pinta(s, c):
        from kivy.graphics import Color, Rectangle
        if getattr(s, "_r", None) is None:
            with s.k.canvas.before:
                s._c = Color(*cor(c)); s._r = Rectangle(pos=s.k.pos, size=s.k.size)
            s.k.bind(pos=lambda i, v: setattr(s._r, "pos", v), size=lambda i, v: setattr(s._r, "size", v))
        else: s._c.rgba = cor(c)

    def adiciona_pack(s, w, o):
        s.modo = "pack"; s.itens = [i for i in s.itens if i[0] is not w]
        ref = o.get("before") or o.get("after")
        pos = len(s.itens)
        if ref is not None:
            for n, i in enumerate(s.itens):
                if i[0] is ref: pos = n if o.get("before") else n + 1
        s.itens.insert(pos, (w, o)); s.refaz()

    def remove_pack(s, w): s.itens = [i for i in s.itens if i[0] is not w]; s.refaz()

    def adiciona_grid(s, w, o):
        s.modo = "grid"; s.itens = [i for i in s.itens if i[0] is not w]; s.itens.append((w, o)); s.refaz()

    def remove_grid(s, w): s.itens = [i for i in s.itens if i[0] is not w]; s.refaz()

    def refaz(s):
        k = s.k; k.clear_widgets()
        if s.modo == "grid": s.refaz_grade(); return
        its = s.itens
        lados = [i[1].get("side", "top") for i in its]
        horiz = [i for i in its if i[1].get("side", "top") in ("left", "right")]
        vert = [i for i in its if i[1].get("side", "top") in ("top", "bottom")]
        if not horiz or not vert:
            k.orientation = "horizontal" if horiz else "vertical"
            s.empilha(k, its, bool(horiz)); return
        k.orientation = "vertical"
        topo = [i for i in vert if i[1].get("side", "top") == "top"]; base = [i for i in vert if i[1].get("side") == "bottom"]
        for i in topo: s.poe(k, i, False)
        meio = BoxLayout(orientation="horizontal", size_hint=(1, 1))
        s.empilha(meio, horiz, True)
        k.add_widget(meio)
        for i in reversed(base): s.poe(k, i, False)
        s.fixo = False
        k.size_hint_y = 1 if any(i[1].get("expand") for i in horiz) else None

    def empilha(s, caixa, its, horizontal):
        ini = [i for i in its if i[1].get("side", "top") in ("top", "left")]
        fim = [i for i in its if i[1].get("side", "top") in ("bottom", "right")]
        for i in ini: s.poe(caixa, i, horizontal)
        if fim and not any(i[1].get("expand") for i in its):
            caixa.add_widget(Widget(size_hint=(1, 1)) if horizontal else Widget(size_hint=(1, 1)))
        for i in reversed(fim): s.poe(caixa, i, horizontal)

    def poe(s, caixa, item, horizontal):
        w, o = item; kk = w.k; f = o.get("fill", "none"); ex = bool(o.get("expand"))
        px, py = o.get("padx", 0), o.get("pady", 0)
        px = (px, px) if not isinstance(px, tuple) else px
        py = (py, py) if not isinstance(py, tuple) else py
        if horizontal:
            kk.size_hint_x = 1 if (ex or f in ("x", "both")) else None
            kk.size_hint_y = 1 if f in ("y", "both") else None
            if kk.size_hint_y is None: w.altura_natural()
            if kk.size_hint_x is None: w.largura_natural()
        else:
            kk.size_hint_x = 1 if f in ("x", "both") else None
            kk.size_hint_y = 1 if (ex or f in ("y", "both")) else None
            if kk.size_hint_y is None: w.altura_natural()
            if kk.size_hint_x is None: w.largura_natural()
        if px != (0, 0) or py != (0, 0): caixa.add_widget(Envolve(w, px, py, horizontal))
        else: caixa.add_widget(kk)

    def refaz_grade(s):
        k = s.k; k.orientation = "vertical"; its = s.itens
        if not its: return
        nl = max(i[1].get("row", 0) for i in its) + 1; nc = max(i[1].get("column", 0) + i[1].get("columnspan", 1) for i in its)
        pesos = getattr(s, "pesos", {})
        for r in range(nl):
            linha = BoxLayout(orientation="horizontal", size_hint_y=None); h = 0; c = 0
            linha.bind(minimum_height=linha.setter("height"))
            while c < nc:
                cel = [i for i in its if i[1].get("row", 0) == r and i[1].get("column", 0) == c]
                if cel:
                    w, o = cel[0]; span = o.get("columnspan", 1); kk = w.k
                    peso = sum(pesos.get(c + d, 0) for d in range(span)); st = o.get("sticky", "")
                    kk.size_hint_x = peso if peso else (1 if "e" in st and "w" in st else None)
                    if kk.size_hint_x is None: w.largura_natural()
                    kk.size_hint_y = None; w.altura_natural()
                    px = o.get("padx", 0)
                    linha.add_widget(Envolve(w, (px, px) if not isinstance(px, tuple) else px, (0, 0), True) if px else kk); c += span
                else:
                    linha.add_widget(Widget(size_hint=(pesos.get(c, 0) or None, None), width=0, height=0)); c += 1
            k.add_widget(linha)

    def columnconfigure(s, c, weight=0, uniform=None, **kw):
        if not hasattr(s, "pesos"): s.pesos = {}
        s.pesos[c] = weight
        if s.modo == "grid": s.refaz()

    def altura_natural(s): pass
    def largura_natural(s): pass


class Envolve(BoxLayout):
    def __init__(s, w, px, py, horizontal):
        BoxLayout.__init__(s, orientation="vertical", padding=(px[0], py[0], px[1], py[1]), size_hint=(w.k.size_hint_x, w.k.size_hint_y))
        s.w = w; s.add_widget(w.k)
        s.bind(minimum_height=lambda i, v: setattr(s, "height", v) if s.size_hint_y is None else None,
               minimum_width=lambda i, v: setattr(s, "width", v) if s.size_hint_x is None else None)


class Tk(Frame):
    classe = "Tk"

    def __init__(s):
        _RAIZ.append(s)
        s.kw = {}; s.filhos = []; s.itens = []; s.modo = None; s.fixo = False; s.master = None; s.pk = None; s.gd = None; s.bindings = {}
        s.k = FloatLayout(); s.corpo = BoxLayout(orientation="vertical"); s.k.add_widget(s.corpo)
        s.cob = False; s.emlaco = False

    def title(s, *a): pass
    def configure(s, **kw):
        if "bg" in kw: Window.clearcolor = cor(kw["bg"])
    config = configure

    def adiciona_pack(s, w, o):
        w.k.size_hint = (1, 1 if o.get("expand") or o.get("fill") in ("y", "both") else None)
        if w.k.size_hint_y is None: w.altura_natural()
        s.itens.append((w, o)); s.corpo.add_widget(w.k)

    def remove_pack(s, w): s.corpo.remove_widget(w.k); s.itens = [i for i in s.itens if i[0] is not w]

    def after(s, ms, f=None, *a):
        if f is None: return None
        return Clock.schedule_once(lambda dt: f(*a), ms / 1000.0)

    def after_cancel(s, ev):
        try: ev.cancel()
        except Exception: pass

    def update(s):
        if s.emlaco: return
        s.emlaco = True
        try: EventLoop.idle()
        except Exception: pass
        finally: s.emlaco = False
    update_idletasks = update

    def mainloop(s): App.get_running_app() or s.executa()

    def executa(s):
        raiz = s
        class A(App):
            def build(a): return raiz.k
        A().run()


class Label(Misc):
    classe = "Label"

    def __init__(s, master=None, **kw):
        k = KLabel(size_hint=(None, None), markup=False)
        s._base(master or raiz_global(), k); s.kw = dict(kw); s.px = 14.0; s.negrito = False; s.mono = None
        k.bind(texture_size=s._tam, width=s._largura)
        s.aplica(dict(kw, **{x: kw[x] for x in ()}))
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)

    def aplica(s, kw):
        k = s.k
        if "font" in kw:
            s.px, s.negrito, s.mono = fonte(kw["font"]); k.font_size = s.px; k.bold = s.negrito
            if s.mono: k.font_name = s.mono
        if "text" in kw: k.text = str(kw["text"])
        if "fg" in kw: k.color = cor(kw["fg"], (1, 1, 1, 1))
        if kw.get("bg"): s.fundo(kw["bg"])
        if "anchor" in kw: s.ancora = kw["anchor"]
        if "justify" in kw: s.just = kw["justify"]
        if "wraplength" in kw: s.wl = kw["wraplength"]
        if "width" in kw and kw["width"]: s.larg_car = kw["width"]
        a = getattr(s, "ancora", "center"); j = getattr(s, "just", None)
        k.halign = j if j in ("left", "right", "center") else ("left" if "w" in a else ("right" if "e" in a else "center")); k.valign = "middle"
        s._largura()
        if s.k.parent is not None: s.altura_natural()

    def fundo(s, c):
        from kivy.graphics import Color, Rectangle
        if getattr(s, "_r", None) is None:
            with s.k.canvas.before:
                s._c = Color(*cor(c)); s._r = Rectangle(pos=s.k.pos, size=s.k.size)
            s.k.bind(pos=lambda i, v: setattr(s._r, "pos", v), size=lambda i, v: setattr(s._r, "size", v))
        else: s._c.rgba = cor(c)

    def _largura(s, *a):
        wl = getattr(s, "wl", 0); k = s.k
        if wl: k.text_size = (wl, None)
        elif k.size_hint_x is not None or getattr(s, "larg_car", 0): k.text_size = (max(k.width, 1), None)
        else: k.text_size = (None, None)

    def _tam(s, i, v):
        if s.k.size_hint_y is None: s.k.height = v[1] + 2 * s.kw.get("pady", 0) + 2
        if s.k.size_hint_x is None and not getattr(s, "larg_car", 0): s.k.width = v[0] + 2 * s.kw.get("padx", 0) + 2

    def altura_natural(s): s.k.height = s.k.texture_size[1] + 2 * s.kw.get("pady", 0) + 2

    def largura_natural(s):
        if getattr(s, "larg_car", 0): s.k.width = s.larg_car * s.px * 0.62
        else: s.k.width = s.k.texture_size[0] + 2 * s.kw.get("padx", 0) + 2
        s._largura()


class Button(Label):
    classe = "Button"

    def __init__(s, master=None, **kw):
        k = KButton(size_hint=(None, None), background_normal="", background_down="")
        s._base(master or raiz_global(), k); s.kw = dict(kw); s.px = 14.0; s.negrito = False; s.mono = None; s.cmd = kw.get("command")
        k.bind(texture_size=s._tam, on_release=s._clique)
        s.aplica(kw)
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)

    def _clique(s, *a):
        if s.kw.get("state") != "disabled" and s.cmd: s.cmd()

    def aplica(s, kw):
        k = s.k
        if "command" in kw: s.cmd = kw["command"]
        if "bg" in kw and kw["bg"]: k.background_color = cor(kw["bg"])
        if "fg" in kw and kw["fg"]: k.color = cor(kw["fg"])
        if "font" in kw:
            s.px, s.negrito, s.mono = fonte(kw["font"]); k.font_size = s.px; k.bold = s.negrito
        if "text" in kw: k.text = str(kw["text"])
        if "wraplength" in kw: s.wl = kw["wraplength"]
        k.halign = "center"; k.valign = "middle"
        k.text_size = (getattr(s, "wl", 0) or max(k.width - 8, 1), None) if (getattr(s, "wl", 0) or k.size_hint_x is not None) else (None, None)

    def _tam(s, i, v):
        if s.k.size_hint_y is None: s.k.height = v[1] + 2 * s.kw.get("pady", 0) + 8
        if s.k.size_hint_x is None: s.k.width = v[0] + 2 * s.kw.get("padx", 6) + 8

    def altura_natural(s): s.k.height = s.k.texture_size[1] + 2 * s.kw.get("pady", 0) + 8
    def largura_natural(s): s.k.width = s.k.texture_size[0] + 2 * s.kw.get("padx", 6) + 8

    def invoke(s): s._clique()


class Checkbutton(Button):
    classe = "Checkbutton"
    marca = ("☐ ", "☑ ")

    def __init__(s, master=None, **kw):
        s.var = kw.get("variable"); s.txt = kw.get("text", ""); s.cb = kw.get("command")
        Button.__init__(s, master, **dict(kw, text="", command=s._alterna, bg=kw.get("bg"), fg=kw.get("fg")))
        s.k.halign = "left"; s.mostra()
        if s.var is not None: s.var.ouvintes.append(lambda *a: s.mostra())

    def mostra(s): s.k.text = s.marca[1 if s.var.get() else 0] + s.txt

    def _alterna(s):
        s.var.set(not s.var.get()); s.mostra()
        if s.cb: s.cb()


class Radiobutton(Checkbutton):
    classe = "Radiobutton"
    marca = ("○ ", "◉ ")

    def __init__(s, master=None, **kw):
        s.valor = kw.get("value"); Checkbutton.__init__(s, master, **kw)

    def mostra(s): s.k.text = s.marca[1 if s.var.get() == s.valor else 0] + s.txt

    def _alterna(s): s.var.set(s.valor); s.mostra()


class Entry(Misc):
    classe = "Entry"

    def __init__(s, master=None, **kw):
        k = TextInput(multiline=False, size_hint=(None, None), write_tab=False)
        s._base(master or raiz_global(), k); s.kw = dict(kw); s.px = 14.0; s.prog = False; s.var = kw.get("textvariable")
        k.bind(text=s._mudou)
        s.aplica(kw)
        if s.var is not None: k.text = str(s.var.get()); s.var.ouvintes.append(lambda *a: s._de_var())
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)

    def _de_var(s):
        if s.k.text != str(s.var.get()): s.prog = True; s.k.text = str(s.var.get()); s.prog = False

    def _mudou(s, i, v):
        if s.prog: return
        if s.var is not None and s.var.get() != v: s.var.v = v; [f("", "", "write") for f in s.var.ouvintes if getattr(f, "__self__", None) is not s]
        f = s.bindings.get("<KeyRelease>")
        if f: f(Ev(keysym="x", widget=s))

    def aplica(s, kw):
        k = s.k
        if "font" in kw: s.px, _, _ = fonte(kw["font"]); k.font_size = s.px
        if "bg" in kw: k.background_color = cor(kw["bg"])
        if "fg" in kw: k.foreground_color = cor(kw["fg"])
        if "insertbackground" in kw: k.cursor_color = cor(kw["insertbackground"])
        if "justify" in kw: k.halign = kw["justify"]
        if "width" in kw: s.larg_car = kw["width"]

    def altura_natural(s): s.k.height = s.px * 2.0 + 2 * s.kw.get("ipady", 0)
    def largura_natural(s): s.k.width = getattr(s, "larg_car", 10) * s.px * 0.7 + 16
    def get(s): return s.k.text

    def insert(s, i, txt):
        s.prog = True; t = s.k.text; n = len(t) if i in ("end", END) else int(i); s.k.text = t[:n] + str(txt) + t[n:]; s.prog = False

    def delete(s, a, b=None):
        s.prog = True; t = s.k.text; i = int(a) if a not in ("end", END) else len(t); j = len(t) if b in ("end", END) else (int(b) if b is not None else i + 1)
        s.k.text = t[:i] + t[j:]; s.prog = False


class Text(Misc):
    classe = "Text"

    def __init__(s, master=None, **kw):
        k = TextInput(multiline=True, readonly=True, size_hint=(None, None), background_normal="", background_active="")
        s._base(master or raiz_global(), k); s.kw = dict(kw); s.px = 14.0; s.linhas = kw.get("height", 10); s.estado = "normal"
        s.aplica(kw)
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)

    def aplica(s, kw):
        k = s.k
        if "font" in kw:
            s.px, _, mono = fonte(kw["font"]); k.font_size = s.px
            if mono: k.font_name = mono
        if "bg" in kw: k.background_color = cor(kw["bg"])
        if "fg" in kw: k.foreground_color = cor(kw["fg"])
        if "height" in kw: s.linhas = kw["height"]
        if "state" in kw: s.estado = kw["state"]
        if "yscrollcommand" in kw: pass

    def altura_natural(s): s.k.height = s.linhas * s.px * 1.5 + 12
    def largura_natural(s): s.k.width = Window.width * 0.9

    def get(s, a="1.0", b="end"): return s.k.text
    def insert(s, i, txt, *tags): s.k.text = s.k.text + str(txt)
    def delete(s, a, b=None): s.k.text = ""
    def tag_configure(s, *a, **k): pass
    tag_config = tag_configure
    def tag_add(s, *a): pass
    def tag_remove(s, *a): pass
    def index(s, ev): return "1.0"
    def see(s, *a): pass
    def yview(s, *a): pass
    def yview_scroll(s, *a): pass


class Scrollbar(Misc):
    classe = "Scrollbar"

    def __init__(s, master=None, **kw):
        s._base(master or raiz_global(), Widget(size_hint=(None, None), size=(0, 0))); s.kw = dict(kw)
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)
    def set(s, *a): pass
    def altura_natural(s): pass
    def largura_natural(s): pass


class OptionMenu(Misc):
    classe = "Menubutton"

    def __init__(s, master, var, *valores, command=None):
        k = Spinner(text=str(var.get()), values=[str(v) for v in valores], size_hint=(None, None))
        s._base(master, k); s.var = var; s.cmd = command; s.px = 14.0; s.menu = Menu(s)
        k.bind(text=s._escolhe)
        var.ouvintes.append(lambda *a: s._de_var())
        if hasattr(master, "filhos"): master.filhos.append(s)

    def _de_var(s):
        if s.k.text != str(s.var.get()): s.k.text = str(s.var.get())

    def _escolhe(s, i, v):
        c = getattr(s, "cmds", {}).get(v)
        if c: c()
        if s.var.get() == v: return
        s.var.v = v
        for f in s.var.ouvintes:
            if getattr(f, "__self__", None) is not s: f("", "", "write")
        if s.cmd: s.cmd(v)

    def __getitem__(s, k): return s.menu if k == "menu" else s.kw.get(k)

    def aplica(s, kw):
        if "font" in kw: s.px, _, _ = fonte(kw["font"]); s.k.font_size = s.px
        if "bg" in kw: s.k.background_color = cor(kw["bg"])
        if "fg" in kw: s.k.color = cor(kw["fg"])

    def altura_natural(s): s.k.height = s.px * 2.0 + 8
    def largura_natural(s): s.k.width = Window.width * 0.5


class Menu:
    def __init__(s, om): s.om = om
    def configure(s, **kw): pass
    config = configure
    def delete(s, a, b=None): s.om.k.values = []
    def add_command(s, label="", command=None):
        s.om.k.values = list(s.om.k.values) + [label]
        s.om.cmds = getattr(s.om, "cmds", {}); s.om.cmds[label] = command


class LabelFrame(Frame):
    classe = "Labelframe"


class Canvas(Misc):
    classe = "Canvas"

    def __init__(s, master=None, **kw):
        w = int(kw.get("width", 100)); h = int(kw.get("height", 100))
        k = CanvasKivy(w, h, kw.get("bg"))
        s._base(master or raiz_global(), k); s.kw = dict(kw); s.livre = k.livre
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)

    def __getattr__(s, n):
        if n in ("k", "kw", "master", "livre"): raise AttributeError(n)
        return getattr(s.k, n)

    def __getitem__(s, k): return s.k[k]
    def aplica(s, kw): s.k.configure(**{x: v for x, v in kw.items() if x in ("width", "height", "bg")})
    def altura_natural(s): pass
    def largura_natural(s): pass
    def yview_scroll(s, *a): pass
    def bind(s, ev, f=None, add=None): s.bindings[ev] = f


class Rolavel(Misc):
    classe = "Canvas"

    def __init__(s, master=None, **kw):
        sv = ScrollView(do_scroll_x=False, size_hint=(1, 1))
        s._base(master or raiz_global(), sv); s.kw = dict(kw)
        s.inner = Frame(s.master, bg=kw.get("bg"))
        s.inner.k.size_hint = (1, None); s.inner.k.bind(minimum_height=s.inner.k.setter("height")); s.inner.fixo = True
        s.inner.k.bind(minimum_height=lambda i, v: setattr(s.inner.k, "height", v))
        s.master.filhos.remove(s.inner)
        sv.add_widget(s.inner.k)
        if hasattr(s.master, "filhos"): s.master.filhos.append(s)
    def yview_scroll(s, *a): pass
    def yview(s, *a): pass
    def altura_natural(s): pass
    def largura_natural(s): pass
