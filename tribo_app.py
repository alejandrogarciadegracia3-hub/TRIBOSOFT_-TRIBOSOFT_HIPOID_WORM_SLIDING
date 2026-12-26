# -*- coding: utf-8 -*-
"""Estrutura da tela do TRIBOCONTATO HIPOIDE para Android: capa, cabecalho, abas e botoes."""
import io, base64
from kivy.app import App
from kivy.core.window import Window
from kivy.core.image import Image as CoreImage
from kivy.uix.boxlayout import BoxLayout
from kivy.uix.floatlayout import FloatLayout
from kivy.uix.button import Button
from kivy.uix.label import Label
from kivy.uix.scrollview import ScrollView
from kivy.uix.image import Image
from kivy.uix.widget import Widget
from kivy.graphics import Color, Ellipse, Line, Rectangle
from kivy.utils import get_color_from_hex as hx
import tribo_android as N
from tribo_capa import CAPA_NOME, CAPA_JPG_B64
from tribo_kivy_canvas import medir

ESC = max(1.0, Window.width / 360.0)
N.ESC = ESC
BG, CARD, HDR, TXT, MUT, ACC = N.BG, N.CARD, N.HDR, N.TXT, N.MUT, N.ACC
PD = int(8 * ESC)

ABAS = (("ENT", "ENTR."), ("RES", "RESULT."), ("GRA", "GRÁF."), ("HRH", "HRH"), ("C3D", "C3D"), ("DES", "DES"), ("C3D1", "C3D1"), ("DES1", "DES1"),
        ("VAL", "VALID."), ("TXT", "TXT"), ("CALC", "CALC"), ("FERR", "FERR C3D"), ("FERR1", "FERR C3D1"), ("GLOS", "GLOSS."))
LINHAS_ABAS = (5, 6, 4)
ACOES = {}


def tam(n): return int(n * ESC)


def fundo(w, cor):
    with w.canvas.before:
        Color(*hx(cor)); r = Rectangle(pos=w.pos, size=w.size)
    w.bind(pos=lambda i, v: setattr(r, "pos", v), size=lambda i, v: setattr(r, "size", v))


def botao(txt, cor=ACC, fg=BG, cmd=None, tamanho=15, altura=44):
    b = Button(text=txt, background_normal="", background_color=hx(cor), color=hx(fg), bold=True, font_size=tam(tamanho), size_hint_y=None, height=tam(altura),
               halign="center", valign="middle")
    b.bind(size=lambda i, v: setattr(i, "text_size", (v[0] - tam(8), None)))
    b.bind(on_release=lambda *a: (cmd or (lambda: ACOES.get(txt, lambda: None)()))())
    return b


def linha(pai, botoes, altura=52):
    fr = BoxLayout(orientation="horizontal", size_hint_y=None, height=tam(altura), spacing=tam(4), padding=(PD, PD // 2))
    for b in botoes: fr.add_widget(b)
    pai.add_widget(fr); return fr


def botao_cheio(pai, txt, cor=ACC, fg=BG):
    linha(pai, [botao(txt, cor, fg)], 44)


def botao_par(pai, itens):
    linha(pai, [botao(t, c, f, tamanho=11, altura=52) for t, c, f in itens], 52)


def rotulo(pai, txt="", cor=MUT, tamanho=10, negrito=False):
    l = Label(text=txt, color=hx(cor), font_size=tam(tamanho), bold=negrito, size_hint_y=None, halign="left", valign="middle")
    l.bind(width=lambda i, v: setattr(i, "text_size", (v - 2 * PD, None)), texture_size=lambda i, v: setattr(i, "height", max(tam(20), v[1])))
    pai.add_widget(l); return l


def pagina_ENT(inn):
    botao_cheio(inn, "CALCULAR CICLOS E PREENCHER N")
    rotulo(inn, "Dados da ENTR: digitado", ACC, 12, True)
    botao_par(inn, [("CALCULAR", ACC, BG), ("HISTÓRICO DE TENSÕES + S-N em Φ ", CARD, ACC)])
    botao_par(inn, [("DESGASTE INCREMENTAL ", CARD, ACC), ("EHL TÉRMICO COMPLETO [N] ", CARD, ACC)])
    rotulo(inn, "", "#4ade80", 10)
    botao_cheio(inn, "Restaurar padrões", CARD, TXT)


def pagina_HRH(inn):
    linha(inn, [botao(t, CARD, ACC, tamanho=12, altura=40) for t in ("HYP1 3/60", "HYP2 6/60", "HYP3 12/60")], 40)
    botao_par(inn, [("A.GRACIA 2 / 60", CARD, ACC), ("HYP4 5 / 96", CARD, ACC)])
    botao_par(inn, [("ENVIAR CASO À ENTR. (campos do bloco hipoide)", CARD, TXT), ("CALCULAR HRH", ACC, BG)])
    botao_cheio(inn, "ENVIAR F, u1, u2 AO CONTATO", CARD, TXT)
    rotulo(inn, "", "#4ade80", 10)


PAGINAS = {"ENT": pagina_ENT, "HRH": pagina_HRH}


class BotaoRedondo(Widget):
    def __init__(s, raio, cmd, **kw):
        Widget.__init__(s, size_hint=(None, None), size=(2 * raio, 2 * raio), **kw)
        s.cmd = cmd
        with s.canvas:
            Color(1, 1, 1, 1); s.disco = Ellipse(pos=s.pos, size=s.size)
            Color(*hx("#142850")); s.anel = Line(ellipse=(s.x, s.y, s.width, s.height), width=3)
        s.bind(pos=s.muda, size=s.muda)

    def muda(s, *a):
        s.disco.pos, s.disco.size = s.pos, s.size; s.anel.ellipse = (s.x, s.y, s.width, s.height)

    def on_touch_down(s, t):
        cx, cy, r = s.center_x, s.center_y, s.width / 2
        if (t.x - cx) ** 2 + (t.y - cy) ** 2 <= r * r: s.cmd(); return True
        return False


def monta_capa(entra):
    fr = FloatLayout()
    fr.add_widget(Image(texture=CoreImage(io.BytesIO(base64.b64decode(CAPA_JPG_B64)), ext="jpg").texture, fit_mode="cover"))
    W, H = Window.width, Window.height
    px = 80
    while px > 8 and medir(CAPA_NOME, px, True, None)[0] > 0.92 * W: px -= 1
    hf = medir(CAPA_NOME, px, True, None)[1]; y = int(0.05 * W)
    for dx, cor in ((3, "#142850"), (0, "#ffffff")):
        fr.add_widget(Label(text=CAPA_NOME, font_size=px, bold=True, color=hx(cor), size_hint=(None, None), size=(W, hf), pos=(dx, H - y - hf - dx)))
    r = tam(34)
    b = BotaoRedondo(r, entra); b.pos = (W / 2 - r, H - y - hf - tam(16) - 2 * r); fr.add_widget(b)
    return fr


class TriboApp(App):
    def build(s):
        Window.clearcolor = hx(BG)
        s.raiz = FloatLayout(); s.pag, s.abas = {}, {}
        casca = BoxLayout(orientation="vertical"); fundo(casca, BG)
        cab = Label(text="TRIBOCONTATO HIPOIDE", color=hx(ACC), bold=True, font_size=tam(20), size_hint_y=None, height=tam(44)); fundo(cab, HDR); casca.add_widget(cab)
        nomes = list(ABAS) + [("SAIR", "SAIR")]; k = 0
        for n in LINHAS_ABAS:
            fr = BoxLayout(orientation="horizontal", size_hint_y=None, height=tam(30), spacing=1)
            for nome, rot in nomes[k:k + n]:
                b = Button(text=rot, background_normal="", background_color=hx(CARD), color=hx(TXT), bold=True, font_size=tam(10 if k < 5 else 9))
                b.bind(on_release=(lambda *a: s.mostra_capa()) if nome == "SAIR" else (lambda *a, nome=nome: s.ir(nome)))
                fr.add_widget(b); s.abas[nome] = b
            k += n; casca.add_widget(fr)
        s.corpo = BoxLayout(); casca.add_widget(s.corpo)
        for nome, rot in ABAS:
            sv = ScrollView(do_scroll_x=False)
            inn = BoxLayout(orientation="vertical", size_hint_y=None); inn.bind(minimum_height=inn.setter("height"))
            if nome in PAGINAS: PAGINAS[nome](inn)
            sv.add_widget(inn); s.pag[nome] = sv
        s.raiz.add_widget(casca)
        s.ir("ENT"); s.mostra_capa()
        return s.raiz

    def ir(s, nome):
        s.corpo.clear_widgets(); s.corpo.add_widget(s.pag[nome])
        for n, b in s.abas.items():
            if n != "SAIR": b.background_color, b.color = (hx(ACC), hx(BG)) if n == nome else (hx(CARD), hx(TXT))

    def mostra_capa(s):
        def entra():
            s.raiz.remove_widget(s.capa); s.ir("ENT")
        s.capa = monta_capa(entra); s.raiz.add_widget(s.capa)
