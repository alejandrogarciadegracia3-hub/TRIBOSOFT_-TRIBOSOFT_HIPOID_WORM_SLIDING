# TRIBOCONTATO HIPOIDE

<p align="center"><img src="foto.jpg" alt="Foto da engrenagem" width="480"></p>

<p align="center"><em>Figura 1. Foto da engrenagem estudada.</em></p>

Simulador de contato lubrificado aço–aço em engrenamentos hipoides de alta redução: geometria do par, contato de Hertz, filme EHL, atrito, temperatura, desgaste, fadiga e veredito de integridade, num único arquivo Python com Tkinter.

> [!IMPORTANT]
> Este é um modelo de estudo, não uma ferramenta validada para projeto de componentes. Nada aqui foi comparado com ensaio do par real. Os números absolutos de vida, desgaste e temperatura devem ser lidos como tendências. Cada grandeza do relatório traz um nível: **[V]** validado numericamente, **[C]** calibrado em dado externo, **[R]** fórmula de referência sem teste numérico no programa, **[N]** não validado.

## Sumário

1. [O que o programa faz](#1-o-que-o-programa-faz)
2. [Os dois módulos de engrenamento](#2-os-dois-módulos-de-engrenamento)
3. [A cadeia de cálculo](#3-a-cadeia-de-cálculo)
4. [A interface](#4-a-interface)
5. [Um caso calculado](#5-um-caso-calculado)
6. [Como executar](#6-como-executar)
7. [Como é verificado](#7-como-é-verificado)
8. [Premissas e limites declarados](#8-premissas-e-limites-declarados)
9. [Aplicativo Android](#9-aplicativo-android)
10. [O estudo geométrico e os documentos de base](#10-o-estudo-geométrico-e-os-documentos-de-base)
11. [Estrutura do repositório](#11-estrutura-do-repositório)
12. [Referências](#12-referências)
13. [Citação e aviso](#13-citação-e-aviso)

**Figuras**

- Figura 1. Foto da engrenagem estudada (início)
- Figura 2. Flanco da coroa, caso HYP1 3/60, lado A (seção 2)
- Figura 3. Viscosidade em função da pressão, Barus e Roelands (seção 3)
- Figura 4. Desenho geométrico da engrenagem (seção 10)
- Figura 5. Simulação do corte de uma engrenagem espiral (seção 10)

---

## 1. O que o programa faz

O ponto de partida é um contato entre dois flancos de aço lubrificados com óleo de engrenagem. O programa calcula esse contato em três níveis que se comunicam:

- **Um contato isolado** (aba ENTR.): raios, carga, velocidades, material e óleo entram à mão, e o programa devolve a elipse de Hertz, o filme, o atrito, a temperatura, o desgaste e a vida.
- **O par worm cônico sobre coroa** (módulo C3D): a geometria do par define onde o contato está, qual a sua elipse, onde ela é cortada pelas bordas do flanco e como a carga se reparte entre os dentes em contato.
- **O par hipoide normal** (módulo C3D1): o mesmo, para pares hipoides com pinhão de poucos dentes, em quatro casos prontos.

Os módulos se integram. O contato que a C3D ou a C3D1 encontra é enviado à ENTR. pelos botões **ENVIAR PONTO** e **ENVIAR CONJUNTO**, e na ENTR. entram só o material, o óleo e os dados do caso. A aba HRH envia o caso, a carga e as velocidades ao contato, e a ENTR. calcula os raios do engrenamento (Litvin exato) e os injeta nos campos de geometria.

Convenção em todo o programa: **o pinhão é a base**. O torque e as cargas são expressos no pinhão, e o lado A é o lado motor (drive), o lado B é o inverso (coast).

## 2. Os dois módulos de engrenamento

| | C3D | C3D1 |
|---|---|---|
| Par | Pinhão worm cônico sobre coroa, em offset | Par hipoide normal |
| Natureza | Caso limite do hipoide: um filete único em espiral, o hipoide de super-redução (SRH) | Hipoide com pinhão de poucos dentes |
| Casos prontos | A. GRACIA 2/60 (z1 = 2, z2 = 60) | HYP1 3/60, HYP2 6/60, HYP3 12/60, HYP4 5/96 |
| Tratamento do contato | Elipse de Hertz cortada nas bordas; multicontato ancorado no ponto triplo; erro de transmissão | Elipse de Hertz cortada nas bordas; malha de borda com alívio |

Os dois são hipoides. No limite de um dente, o hipoide degenera em rosca sem-fim cônica: esse é o caso da C3D.

**Bordas do flanco.** As quatro bordas consideradas são o topo da coroa, a ponta do pinhão (raiz), a borda interna (DI) e a borda externa (DE). Quando a elipse de Hertz atinge uma borda, ela é cortada, e a pressão passa a ser a da **malha de borda**: uma pressão elástica em grade, calculada em todos os pontos cortados de cada borda, sem alívio e com o alívio único de projeto. Em cada borda da coroa (DI, DE e topo), o juiz do alívio compara os alívios testados com a ausência de alívio, e vence o de menor pressão máxima.

<p align="center"><img src="flanco_hipoide_HYP1.png" alt="Flanco da coroa, caso HYP1 3/60, lado A" width="560"></p>

*Figura 2. Gráfico do próprio programa, caso HYP1 3/60, lado A (motor): flanco da coroa entre o topo, o primitivo e a raiz, e entre as bordas DI e DE. A linha clara cheia é a faixa útil do caminho de contato, e as elipses de Hertz são as dos dentes em contato.*

**Ry único.** Em cada lado, um único raio de projeto Ry é aplicado a todos os contatos. O programa compara o Ry de projeto, o Ry exigido e o Ry efetivo que a geração realmente entrega, e avisa quando a razão passa de 1.

## 3. A cadeia de cálculo

```mermaid
flowchart LR
    G["Geometria do par<br/>HRH, C3D, C3D1"] --> C["Contato<br/>elipse de Hertz,<br/>bordas, multicontato"]
    C --> E["Filme EHL<br/>fórmulas fechadas e<br/>EHL térmico completo"]
    E --> A["Atrito misto<br/>e temperatura"]
    A --> D["Desgaste incremental"]
    C --> T["Tensões e histórico<br/>Boussinesq, Φ(z)"]
    T --> F["Fadiga<br/>S-N e Miner"]
    D --> V["Veredito<br/>de integridade"]
    F --> V
    A --> V
```

- **Contato.** Hertz para contato elíptico, com arrastamento em ângulo qualquer.
- **Filme (fórmulas fechadas).** Hamrock–Dowson para contato elíptico, Chittenden e Paouris para o arrastamento nos eixos e em ângulo.
- **EHL térmico completo [N].** Resolve o isotérmico (Reynolds por volumes finitos, deformação elástica, Newton amortecido, com continuação em α) e acopla a temperatura em até 14 iterações. Converge quando a variação final de temperatura é menor que 0,5 K e o mérito do resíduo é menor que 2e-2. Se o isotérmico não fecha, o programa devolve o **EHL parcial**: a última etapa convergida, como limite inferior do filme.
- **Viscosidade.** Walther (ASTM D341) para a temperatura. Roelands para a pressão, com o índice Z fixo, derivado do coeficiente α de baixa pressão na temperatura de bulk. O campo α da tela é o único dado; Z sai dele.
- **Atrito.** O atrito misto pondera o atrito das asperezas e o atrito do fluido, que vem do cisalhamento de Eyring integrado na elipse de contato.
- **Temperatura.** Flash de Blok (fonte móvel, fluxo de Coulomb semielíptico), válido para Pe ≥ 10, com partição entre os corpos por temperaturas de superfície iguais. O programa traz também a solução de fonte móvel exata de Carslaw e Jaeger, contínua em Pe.
- **Desgaste.** Archard, com desgaste incremental e realimentação da geometria (opcional, mais lento).
- **Tensões e fadiga.** Campo de Boussinesq, histórico de tensões, critério multiaxial Φ(z) com componente hidrostática, curva S-N e dano acumulado de Miner. Flexão no pé do dente, com as formas de dente das normas ISO 6336-3 e ISO 10300-3.
- **Incerteza.** Percentis P5, P50 e P95 por amostragem de ν40, ν100, α, Tb e Ra, e envelope de validade (ENV): fora das faixas, o programa avisa.

<p align="center"><img src="viscosidade_pressao.png" alt="Viscosidade em função da pressão, Barus e Roelands" width="520"></p>

*Figura 3. A viscosidade do mesmo óleo com as duas leis, calculada pelo programa para o caso padrão da aba ENTR.*

## 4. A interface

Uma janela com a capa de entrada e 14 abas em três linhas. O botão **SAIR** volta à capa.

| Aba | Conteúdo |
|---|---|
| ENTR. | Entradas do contato (geometria, carga, aço, óleo, atrito e limites), cálculo dos raios do engrenamento (Litvin exato ZI para o hipoide, botão **GERAR E INJETAR RAIOS**), **CALCULAR**, histórico de tensões, desgaste incremental e **EHL TÉRMICO COMPLETO [N]** |
| RESULT. | Veredito do contato, valores principais, barras de utilização e faixas de incerteza (P5 / P50 / P95) |
| GRÁF. | Gráficos do contato |
| HRH | Hipoide de alta redução: campos do par, os cinco casos e o envio do caso, da carga e das velocidades à ENTR. |
| C3D | Par worm cônico sobre coroa: geometria, contato, bordas e alívio, multicontato, erro de transmissão, pinhão gerado, veredito |
| DES | Planta CAD do par worm: coroa, espiral e pinhão em offset |
| C3D1 | Par hipoide: os quatro casos, geometria e máquina, contato, bordas, malha e veredito, gráficos |
| DES1 | Planta CAD do par hipoide |
| VALID. | Executa as suítes de verificação dentro do programa |
| TXT | Grava o relatório em arquivo de texto |
| CALC | Passo variável do pinhão worm |
| FERR C3D | Ferramenta do pinhão e da coroa do par worm |
| FERR C3D1 | Ferramenta do pinhão e da coroa do par hipoide |
| GLOSS. | Glossário técnico: termos, símbolos e letras, com a fórmula efetivamente usada em cada um |

As abas C3D e C3D1 abrem com **DADOS DO CÁLCULO** aberto e **REFINAMENTO** logo abaixo.

## 5. Um caso calculado

Caso padrão da aba ENTR., sem alterar nenhum campo: F = 1000 N, u1 = 8 m/s, u2 = 0,3 m/s, óleo ν40 = 148 cSt, ν100 = 15,5 cSt, α = 2·10⁻⁸ Pa⁻¹, Tb = 75 °C. O EHL térmico foi calculado em malha 20×8.

| Grandeza | Valor |
|---|---:|
| Semieixos da elipse a / b | 0,391 / 1,446 mm |
| Pressão máxima p0 / média pm | 843,4 / 562,3 MPa |
| Filme mínimo, fórmula fechada | 0,710 µm |
| Filme no centro, fórmula fechada | 0,915 µm |
| Λ (filme mínimo / rugosidade) | 0,974 |
| Fração de carga nas asperezas | 0,186 |
| Atrito dinâmico (misto) | 0,066 |
| Filme mínimo, EHL isotérmico / térmico | 0,626 / 0,408 µm |
| Atrito de tração, EHL isotérmico / térmico | 0,051 / 0,017 |
| Temperatura máxima do filme, EHL térmico | 201 °C |

Estes números mostram o comportamento do modelo com os dados padrão, não um componente real. Os dados de óleo, atrito, desgaste e limites do caso padrão são estimados, e o relatório marca como **[N]** o que não foi validado.

## 6. Como executar

**Requisitos:** Python 3 e Tkinter, só biblioteca padrão. Sem NumPy e sem matplotlib. A foto da capa usa Pillow, se estiver instalado; sem ele, a capa abre sem a foto. Alvo: Pydroid 3 (Android).

```bash
python TRIBOCONTATO_HIPOIDE.py                # interface gráfica
python TRIBOCONTATO_HIPOIDE.py --c3d          # relatório do par worm cônico
python TRIBOCONTATO_HIPOIDE.py --c3d1 "HYP1 3/60"   # relatório de um caso hipoide
python TRIBOCONTATO_HIPOIDE.py --historico    # histórico de tensões e S-N em Φ
python TRIBOCONTATO_HIPOIDE.py --ehl-termico  # EHL térmico completo do caso padrão
```

Os casos da C3D1 são `HYP1 3/60`, `HYP2 6/60`, `HYP3 12/60` e `HYP4 5/96`. O caso `A. GRACIA 2/60` é o da C3D e da aba HRH, que traz os cinco.

No Pydroid 3, abra o arquivo e execute. Na ENTR., **CALCULAR** roda o cálculo padrão. O histórico de tensões, o desgaste incremental e o EHL térmico completo são opcionais e mais lentos, e ficam em botões próprios, com o tempo de execução visível junto ao botão.

## 7. Como é verificado

O programa traz cinco suítes de verificação, que rodam pela linha de comando ou na aba VALID.:

| Suíte | Opção | O que confere |
|---|---|---|
| BÁSICA | `--validar` | Núcleo do contato, com dados externos |
| C3D | `--validar-c3d` | Geometria e contato do par, contra uma varredura independente de raízes |
| v11 | `--validar-v11` | Atrito misto, cota estacionária, Φ(z), contato em grade e desgaste incremental |
| EHL | `--validar-ehl` | Jacobiano analítico contra diferenças finitas, núcleos térmicos, filme contra Hamrock–Dowson, convergência térmica, integração ao relatório |
| HISTÓRICO | `--validar-hist` | Histórico de tensões e dano de Miner |

Cada teste é um número calculado contra uma referência, com tolerância declarada. Os valores de referência vêm de fórmulas fechadas e de resultados publicados: Paouris et al. na suíte BÁSICA, e Nakagawa et al. nas suítes BÁSICA e C3D.

## 8. Premissas e limites declarados

- **Sem validação experimental.** Nenhum resultado foi comparado com ensaio do par real. O que o programa chama de validado é a conferência numérica contra fórmula fechada ou solução publicada.
- **Parâmetros [N].** Atrito das asperezas, tensão de Eyring τ0, coeficiente hidrostático λ, concentração de pressão nas asperezas, coeficiente de Archard e os limites de projeto são premissas estáticas, marcadas no relatório.
- **Lei de pressão–viscosidade.** A Roelands é mais realista que a exponencial de Barus em pressão alta, mas a literatura registra que ela, por sua vez, subestima a viscosidade em pressões muito altas. Com os dados disponíveis do óleo, ela é a melhor lei possível; nenhum dado medido de viscosidade em pressão foi usado.
- **Flash de Blok.** Abaixo de Pe = 10 a condução domina, o flash de Blok não se aplica e o relatório mostra T_flash como n/a.
- **Faixa de temperatura.** A viscosidade de Walther é limitada a 400 °C, e o programa avisa quando a temperatura do filme passa de 300 °C: o resultado passa a ser qualitativo.
- **Malha de borda.** É orientativa e estática: pressão elástica em grade, sem a dinâmica do engrenamento.
- **SRH real.** O programa avisa que o par real pode ter dente mais fundo que o modelado.
- **Cálculos longos.** O EHL térmico, o histórico de tensões e o desgaste incremental bloqueiam a interface enquanto rodam. No celular isso leva mais tempo que num computador.

## 9. Aplicativo Android

A pasta `android/` contém um projeto para gerar um aplicativo Android do mesmo programa. O código da interface é o mesmo do arquivo principal: uma camada que imita o subconjunto do Tkinter que o programa usa, sobre Kivy, de modo que a interface não é reescrita. O arquivo `android/tribo_android.py` é gerado a partir de `TRIBOCONTATO_HIPOIDE.py` pelo script `android/gerar_tribo_android.py`; a fonte é sempre o programa principal.

O compilador está em `.github/workflows/apk.yml`, e o passo a passo para gerar o APK pelo celular está em `android/GUIA_APK.txt`.

> [!NOTE]
> A camada Tkinter sobre Kivy e a geração do APK **não foram executadas em Kivy real nem em aparelho**. O que foi testado é o núcleo de cálculo (resultado idêntico ao do programa principal nos quatro casos HYP e na C3D) e a construção da interface sobre um Kivy simulado, com as 14 abas abertas e o cálculo da C3D1 rodando. Texto colorido do glossário vira texto simples, e a disposição de alguns campos é aproximada.

## 10. O estudo geométrico e os documentos de base

O programa nasce de um estudo geométrico e cinemático de engrenagens cônicas espirais e hipoides. Primeiro foram estudadas as superfícies, a geração das curvas e o movimento relativo. Depois essa base foi organizada em um modelo geral de contato.

<p align="center"><img src="desenho_geometrico.jpg" alt="Desenho geométrico da engrenagem" width="320"></p>

<p align="center"><em>Figura 4. Desenho geométrico da engrenagem, que deu origem ao estudo.</em></p>

A investigação aborda a espiral de Arquimedes, sua representação plana e cônica, os ângulos associados à curva e as relações geométricas relevantes para a geração de dentes. Também examina o percurso de contato entre flancos conjugados, distinguindo a trajetória do ponto de contato da linha de contato instantânea.

<p align="center"><img src="simulacao_corte_espiral.gif" alt="Simulação de corte de engrenagem espiral" width="420"></p>

<p align="center"><em>Figura 5. Simulação do corte de uma engrenagem espiral.</em></p>

A comparação entre engrenagens espirais de eixos intersectantes e engrenagens hipoides considera o *offset* entre os eixos e suas consequências para a cinemática e para o deslizamento. O estudo também diferencia o contato geométrico ideal do contato sob carga, no qual a deformação elástica modifica a distribuição de pressão e a região efetiva de contato.

O desenvolvimento avança para uma estrutura geral aplicável a superfícies engrenadas:

**superfícies parametrizadas → conjugação geométrica e cinemática → linha de contato → movimento relativo → deformação → pressão → microtopologia → comportamento tribológico.**

Essa formulação separa a geometria das superfícies dos fenômenos físicos que surgem quando o contato é carregado e lubrificado. Ela não afirma que todas as formulações estejam validadas experimentalmente.

| Documento | Conteúdo |
|---|---|
| `documentos/ENGRENAMENTOS_ESPIRAIS_HIPOIDES.docx` | Estudo geométrico: espiral de Arquimedes, percurso de contato, distinção entre ângulo de pressão e trajetória de contato, e o worm cônico como caso limite do hipoide |
| `documentos/MAIN_TRIBOSOFT.docx` | O MAIN: formulação matemática do contato (superfícies, contato, ease-off, carga, pressão, microtopologia, percurso tribológico), com 39 seções e os módulos E1 a E5. É a base das fórmulas do programa. Na seção 10 ele apresenta a viscosidade exponencial como aproximação simples, que não vale para todo lubrificante e toda faixa de pressão; o programa usa a lei de Roelands |
| `documentos/MAIN_NOVO_v11.docx` | Formulação operacional: fadiga multiaxial, atrito misto e desgaste incremental com realimentação, com o nível de verificação de cada elemento. Aponta para `TRIBOCONTATO_HIPOIDE.py` como implementação de referência |

## 11. Estrutura do repositório

```text
.
├── README.md
├── TRIBOCONTATO_HIPOIDE.py            # o programa: modelo, interface, gráficos, glossário
├── documentos/
│   ├── ENGRENAMENTOS_ESPIRAIS_HIPOIDES.docx
│   ├── MAIN_TRIBOSOFT.docx
│   └── MAIN_NOVO_v11.docx
├── android/                           # projeto do aplicativo Android
│   ├── GUIA_APK.txt
│   ├── gerar_tribo_android.py
│   └── ...
├── foto.jpg                           # figuras do README, na raiz
├── flanco_hipoide_HYP1.png
├── viscosidade_pressao.png
├── desenho_geometrico.jpg
├── simulacao_corte_espiral.gif
└── .github/workflows/apk.yml          # compilador do APK
```

## 12. Referências

| Parte do modelo | Fonte |
|---|---|
| Contato de Hertz, campo de Boussinesq | Johnson, K. L. *Contact Mechanics*. Cambridge University Press, 1985. |
| Espessura do filme, contato elíptico | Hamrock, B. J.; Dowson, D. Isothermal elastohydrodynamic lubrication of point contacts, Parte III. *ASME J. Lubrication Technology*, 1977. |
| Filme com arrastamento angular e dados de validação | Paouris, L. et al. *Proc. IMechE Part C* 230 (7–8), 2016. |
| Hipoides de alta redução, dados de validação | Nakagawa et al. *Trans. JSME* 90 (939), 2024. |
| Relações geométricas e de força do hipoide | Stadtfeld, H. J. *Gear Technology*, ago. 2011. |
| Temperatura de flash | Blok, fonte móvel, partição por temperaturas iguais, conforme o MAIN seções 11 e 20; Carslaw, H. S.; Jaeger, J. C. *Conduction of Heat in Solids*, 2. ed. Oxford University Press, 1959. |
| Viscosidade e pressão | Roelands, C. J. A. Correlational aspects of the viscosity-temperature-pressure relationship of lubricating oils. Tese, Delft, 1966. |
| Limite da Roelands em pressão muito alta | Bair, S.; Liu, Y.; Wang, Q. J. The pressure–viscosity coefficient for Newtonian EHL film thickness with general piezoviscous response. *J. Tribology* 128 (2006) 624–631. |
| Viscosidade e temperatura | ASTM D341 (Walther). |
| Desgaste | Archard, J. F. *J. Applied Physics* 24 (1953) 981–988. |
| Dano acumulado de fadiga | Miner, M. A. *J. Applied Mechanics* 12 (1945) A159–A164. |
| Flexão e pitting de engrenagens | ISO 6336, ISO 10300 e ISO 23509, citadas no relatório do programa. |

## 13. Citação e aviso

Se usar este trabalho, cite também as fontes acima.

> [!IMPORTANT]
> Este é um modelo de estudo. Não é uma ferramenta validada para projeto de componentes. Os números absolutos de vida, desgaste e temperatura devem ser lidos como tendências, não como previsões, até que os parâmetros marcados **[N]** sejam calibrados com dados do par real.
