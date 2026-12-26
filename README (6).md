# TRIBOCONTATO HIPOIDE

<p align="center"><img src="SBP_2236-1.jpg" alt="Pinhão tipo rosca cônica engrenado a uma coroa" width="480"></p>

<p align="center"><em>Figura 1. Pinhão tipo rosca cônica engrenado a uma coroa: o tipo de par que o trabalho estuda.</em></p>

Simulador de contato lubrificado aço–aço em engrenamentos hipoides de alta redução: geometria do par, contato de Hertz, filme EHL, atrito, temperatura, desgaste, fadiga e veredito de integridade, num único arquivo Python com Tkinter.

> [!IMPORTANT]
> Este é um modelo de estudo, não uma ferramenta validada para projeto de componentes. Nada aqui foi comparado com ensaio do par real. Os números absolutos de vida, desgaste e temperatura devem ser lidos como tendências. Cada grandeza do relatório traz um nível: **[V]** validado numericamente, **[C]** calibrado em dado externo, **[R]** fórmula de referência sem teste numérico no programa, **[N]** não validado.

## Sumário

1. [Introdução](#1-introdução)
2. [O que o programa faz](#2-o-que-o-programa-faz)
3. [Os dois módulos de engrenamento](#3-os-dois-módulos-de-engrenamento)
4. [A cadeia de cálculo](#4-a-cadeia-de-cálculo)
5. [A interface](#5-a-interface)
6. [Um caso calculado](#6-um-caso-calculado)
7. [Como executar](#7-como-executar)
8. [Como é verificado](#8-como-é-verificado)
9. [Premissas e limites declarados](#9-premissas-e-limites-declarados)
10. [Aplicativo Android](#10-aplicativo-android)
11. [Estrutura do repositório](#11-estrutura-do-repositório)
12. [Referências](#12-referências)
13. [Citação e aviso](#13-citação-e-aviso)

**Figuras**

- Figura 1. Pinhão tipo rosca cônica engrenado a uma coroa (início)
- Figura 2. Planta geométrica do par, com a espiral, o offset e os processos de corte (seção 1)
- Figura 3. Simulação do corte de uma engrenagem cônica espiral (seção 1)
- Figura 4. Painel da aba C3D, caso A. Gracia 2/60 (seção 5)
- Figura 5. Painel da aba C3D1, caso HYP4 5/96 (seção 5)
- Figura 6. Flanco da coroa, caso HYP1 3/60, lado A (seção 3)

---

## 1. Introdução

Este trabalho começou como uma pergunta de geometria: o que é, matematicamente, uma engrenagem cônica espiral, e o que muda quando os eixos deixam de se cruzar e o par passa a ser hipoide. Daí ele seguiu em três passos, cada um apoiado no anterior: o estudo geométrico, o modelo matemático do contato lubrificado e o programa que calcula esse modelo.

### 1.1 O estudo geométrico: `ENGRENAMENTOS_ESPIRAIS_HIPOIDES.docx`

O ponto de partida é o documento de estudo das engrenagens cônicas espirais e hipoides. Ele parte de uma observação simples: a espiral de uma engrenagem cônica é consequência de um passo circular regular aplicado sobre um cone, onde o conceito de hélice não se aplica. No torno, com avanço constante ao longo da geratriz e rotação constante, a curva gerada é uma espiral de Arquimedes. No limite de um único dente, o hipoide degenera em uma rosca sem-fim cônica.

<p align="center"><img src="20260922_123620.jpg" alt="Planta geométrica do par: espiral, offset, ângulo do passo e processos de corte" width="360"></p>

<p align="center"><em>Figura 2. Planta geométrica do par, com a coroa, a espiral, o pinhão em offset e os processos de corte face milling, face hobbing, form milling e hobbing.</em></p>

A Figura 2 é a planta que reúne o estudo: a espiral sobre a coroa, o raio polar e a tangente a 32°, o offset entre os eixos, o ângulo de 48°, o ângulo de passo de 11° do pinhão e os processos de corte.

O documento percorre, nesta ordem:

- **A espiral e o cone.** A espiral de Arquimedes plana, o ângulo entre o raio polar e a tangente (ψ = arctan θ) e o ângulo entre o raio polar e a normal (φ = arctan 1/θ), que são complementares. Depois a espiral sobre o cone, com a parametrização em X, Y e Z e o comprimento de arco por integral fechada.
- **O percurso de contato.** A distinção entre ângulo de pressão, linha de contato e trajetória do ponto de contato. Mesmo num par perfeitamente conjugado há deslizamento, mais de um par de dentes transmite carga ao mesmo tempo, e o offset do hipoide soma uma componente de velocidade na largura do dente. Sob carga, a conjugação geométrica não muda: o que muda é a distribuição de pressão, a divisão de carga entre os pares e o erro de transmissão carregado.
- **A fabricação.** O fresamento convencional, com o divisor ligado ao fuso por uma cadeia de engrenagens, e a geração Gleason por face milling e face hobbing. A cinemática do cutter (ângulos q, s, j e i, e o raio do cutter inclinado como elipse), os ajustes básicos da máquina (Q, S, J, I, ângulo de raiz, cabeçote, base deslizante, offset e razão de rolamento) e a receita de produção em oito etapas.
- **O ângulo de espiral do pinhão.** O valor de cerca de 50°, usual no pinhão hipoide automotivo, não é uma constante: a diferença entre os ângulos de espiral do pinhão e da coroa decorre da geometria do offset, e o valor absoluto é uma escolha de projeto.
- **O worm cônico de super-redução.** A construção do pinhão worm cônico conjugado a uma coroa Formate, no caso m = 6, Z2 = 60, cone de passo de 158°, offset de 133,7 mm orientado a 48°, pinhão de duas entradas e relação 30:1, com ângulos de pressão distintos nos flancos motor e inverso.

<p align="center"><img src="Eloid_spiral_bevel_gear_cutting_sim360P_2.gif" alt="Simulação de corte de engrenagem cônica espiral" width="420"></p>

<p align="center"><em>Figura 3. Simulação do corte de uma engrenagem cônica espiral.</em></p>

### 1.2 O modelo matemático: `MAIN_TRIBOSOFT.docx`

Com a geometria entendida, o passo seguinte foi o contato lubrificado. O MAIN, de nome TRIBO_SOFT, é o modelo matemático e computacional que parte da geometria e do movimento relativo dos flancos e chega à integridade da superfície. Ele se organiza em cinco estruturas, de E1 a E5: a estrutura geral, a definição matemática do contato cinemático, a formação do volume tribológico de contato, as solicitações nesse volume e a resistência e a integridade. A cadeia que ele formaliza é:

**superfícies dos flancos → contato geométrico → linha de contato → movimento da linha → ease-off → carga → campo de pressão → microtopologia → percurso tribológico.**

Em seguida ele traz o domínio mecânico, o material, a rugosidade, o lubrificante, a temperatura e a vida cíclica, e quantifica micropitting, macropitting, desgaste, vida e dano acumulado, com a formulação computacional, a verificação e as limitações do modelo.

### 1.3 A formulação operacional: `MAIN_NOVO_v11.docx`

O novo MAIN reestrutura o anterior em termos operacionais. Ele troca as simplificações da primeira versão do código por formulações mais completas: fadiga multiaxial por profundidade, atrito misto com temperatura e desgaste incremental com realimentação da geometria. Cada elemento recebe um nível de verificação, e o documento declara que nada do que é novo foi validado contra dado experimental. Ele aponta para `TRIBOCONTATO_HIPOIDE.py` como a implementação de referência.

### 1.4 O programa: `TRIBOCONTATO_HIPOIDE.py`

O programa reúne os três passos em um único arquivo. A geometria do estudo, o par worm cônico de super-redução e o hipoide normal, define onde o contato está e qual a sua elipse. A cadeia do MAIN calcula, a partir daí, o filme, o atrito, a temperatura, o desgaste, a fadiga e o veredito. Os módulos C3D e C3D1 são o estudo geométrico transformado em cálculo, e a aba ENTR. é o modelo de contato do MAIN.

| Etapa | Documento ou arquivo | Papel |
|---|---|---|
| 1 | `ENGRENAMENTOS_ESPIRAIS_HIPOIDES.docx` | Geometria e cinemática das engrenagens espirais e hipoides, e do worm cônico de super-redução |
| 2 | `MAIN_TRIBOSOFT.docx` | Modelo matemático do contato lubrificado, da geometria à integridade |
| 3 | `MAIN_NOVO_v11.docx` | Formulação operacional: fadiga multiaxial, atrito misto, desgaste incremental |
| 4 | `TRIBOCONTATO_HIPOIDE.py` | O programa que calcula tudo isso |

Os três documentos de base estão em `documentos/`. A Figura 1, a Figura 2 e a Figura 3 são as precursoras do trabalho: foi buscando entender os pares hipoides de super-redução e os hipoides em geral que o estudo geométrico começou, e é dele que o MAIN e o programa descendem.

## 2. O que o programa faz

O ponto de partida é um contato entre dois flancos de aço lubrificados com óleo de engrenagem. O programa calcula esse contato em três níveis que se comunicam:

- **Um contato isolado** (aba ENTR.): raios, carga, velocidades, material e óleo entram à mão, e o programa devolve a elipse de Hertz, o filme, o atrito, a temperatura, o desgaste e a vida.
- **O par worm cônico sobre coroa** (módulo C3D): a geometria do par define onde o contato está, qual a sua elipse, onde ela é cortada pelas bordas do flanco e como a carga se reparte entre os dentes em contato.
- **O par hipoide normal** (módulo C3D1): o mesmo, para pares hipoides com pinhão de poucos dentes, em quatro casos prontos.

Os módulos se integram. O contato que a C3D ou a C3D1 encontra é enviado à ENTR. pelos botões **ENVIAR PONTO** e **ENVIAR CONJUNTO**, e na ENTR. entram só o material, o óleo e os dados do caso. A aba HRH envia o caso, a carga e as velocidades ao contato, e a ENTR. calcula os raios do engrenamento (Litvin exato) e os injeta nos campos de geometria.

Convenção em todo o programa: **o pinhão é a base**. O torque e as cargas são expressos no pinhão, e o lado A é o lado motor (drive), o lado B é o inverso (coast).

## 3. Os dois módulos de engrenamento

| | C3D | C3D1 |
|---|---|---|
| Par | Pinhão worm cônico sobre coroa, em offset | Par hipoide normal |
| Natureza | Caso limite do hipoide: um filete único em espiral, o hipoide de super-redução (SRH) | Hipoide com pinhão de poucos dentes |
| Casos prontos | A. GRACIA 2/60 (z1 = 2, z2 = 60) | HYP1 3/60, HYP2 6/60, HYP3 12/60, HYP4 5/96 |
| Tratamento do contato | Elipse de Hertz cortada nas bordas; multicontato ancorado no ponto triplo; erro de transmissão | Elipse de Hertz cortada nas bordas; malha de borda com alívio |

Os dois são hipoides. No limite de um dente, o hipoide degenera em rosca sem-fim cônica: esse é o caso da C3D.

**Bordas do flanco.** As quatro bordas consideradas são o topo da coroa, a ponta do pinhão (raiz), a borda interna (DI) e a borda externa (DE). Quando a elipse de Hertz atinge uma borda, ela é cortada, e a pressão passa a ser a da **malha de borda**: uma pressão elástica em grade, calculada em todos os pontos cortados de cada borda, sem alívio e com o alívio único de projeto. Em cada borda da coroa (DI, DE e topo), o juiz do alívio compara os alívios testados com a ausência de alívio, e vence o de menor pressão máxima.

<p align="center"><img src="flanco_hipoide_HYP1.png" alt="Flanco da coroa, caso HYP1 3/60, lado A" width="560"></p>

*Figura 6. Gráfico do próprio programa, caso HYP1 3/60, lado A (motor): flanco da coroa entre o topo, o primitivo e a raiz, e entre as bordas DI e DE. A linha clara cheia é a faixa útil do caminho de contato, e as elipses de Hertz são as dos dentes em contato.*

**Ry único.** Em cada lado, um único raio de projeto Ry é aplicado a todos os contatos. O programa compara o Ry de projeto, o Ry exigido e o Ry efetivo que a geração realmente entrega, e avisa quando a razão passa de 1.

## 4. A cadeia de cálculo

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

## 5. A interface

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

As duas figuras seguintes reúnem telas do programa executado. A Figura 4 mostra a aba C3D no caso A. Gracia 2/60, antes e depois do alívio de extremidade, junto com as abas DES, CALC e FERR C3D. A Figura 5 mostra a aba C3D1 no caso HYP4 5/96, lado A (motor), junto com FERR C3D1 e DES1.

<p align="center"><img src="painel_geral_C3D.png" alt="Painel da aba C3D, caso A. Gracia 2/60" width="720"></p>

<p align="center"><em>Figura 4. Painel da aba C3D, caso A. Gracia 2/60, com DES, CALC e FERR C3D.</em></p>

<p align="center"><img src="painel_geral_C3D1.png" alt="Painel da aba C3D1, caso HYP4 5/96" width="720"></p>

<p align="center"><em>Figura 5. Painel da aba C3D1, caso HYP4 5/96, lado A (motor), com FERR C3D1 e DES1.</em></p>

## 6. Um caso calculado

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

## 7. Como executar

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

## 8. Como é verificado

O programa traz cinco suítes de verificação, que rodam pela linha de comando ou na aba VALID.:

| Suíte | Opção | O que confere |
|---|---|---|
| BÁSICA | `--validar` | Núcleo do contato, com dados externos |
| C3D | `--validar-c3d` | Geometria e contato do par, contra uma varredura independente de raízes |
| v11 | `--validar-v11` | Atrito misto, cota estacionária, Φ(z), contato em grade e desgaste incremental |
| EHL | `--validar-ehl` | Jacobiano analítico contra diferenças finitas, núcleos térmicos, filme contra Hamrock–Dowson, convergência térmica, integração ao relatório |
| HISTÓRICO | `--validar-hist` | Histórico de tensões e dano de Miner |

Cada teste é um número calculado contra uma referência, com tolerância declarada. Os valores de referência vêm de fórmulas fechadas e de resultados publicados: Paouris et al. na suíte BÁSICA, e Nakagawa et al. nas suítes BÁSICA e C3D.

## 9. Premissas e limites declarados

- **Sem validação experimental.** Nenhum resultado foi comparado com ensaio do par real. O que o programa chama de validado é a conferência numérica contra fórmula fechada ou solução publicada.
- **Parâmetros [N].** Atrito das asperezas, tensão de Eyring τ0, coeficiente hidrostático λ, concentração de pressão nas asperezas, coeficiente de Archard e os limites de projeto são premissas estáticas, marcadas no relatório.
- **Lei de pressão–viscosidade.** A Roelands é mais realista que a exponencial de Barus em pressão alta, mas a literatura registra que ela, por sua vez, subestima a viscosidade em pressões muito altas. Com os dados disponíveis do óleo, ela é a melhor lei possível; nenhum dado medido de viscosidade em pressão foi usado.
- **Flash de Blok.** Abaixo de Pe = 10 a condução domina, o flash de Blok não se aplica e o relatório mostra T_flash como n/a.
- **Faixa de temperatura.** A viscosidade de Walther é limitada a 400 °C, e o programa avisa quando a temperatura do filme passa de 300 °C: o resultado passa a ser qualitativo.
- **Malha de borda.** É orientativa e estática: pressão elástica em grade, sem a dinâmica do engrenamento.
- **SRH real.** O programa avisa que o par real pode ter dente mais fundo que o modelado.
- **Cálculos longos.** O EHL térmico, o histórico de tensões e o desgaste incremental bloqueiam a interface enquanto rodam. No celular isso leva mais tempo que num computador.

## 10. Aplicativo Android

A pasta `android/` contém um projeto para gerar um aplicativo Android do mesmo programa. O código da interface é o mesmo do arquivo principal: uma camada que imita o subconjunto do Tkinter que o programa usa, sobre Kivy, de modo que a interface não é reescrita. O arquivo `android/tribo_android.py` é gerado a partir de `TRIBOCONTATO_HIPOIDE.py` pelo script `android/gerar_tribo_android.py`; a fonte é sempre o programa principal.

O compilador está em `.github/workflows/apk.yml`, e o passo a passo para gerar o APK pelo celular está em `android/GUIA_APK.txt`.

> [!NOTE]
> A camada Tkinter sobre Kivy e a geração do APK **não foram executadas em Kivy real nem em aparelho**. O que foi testado é o núcleo de cálculo (resultado idêntico ao do programa principal nos quatro casos HYP e na C3D) e a construção da interface sobre um Kivy simulado, com as 14 abas abertas e o cálculo da C3D1 rodando. Texto colorido do glossário vira texto simples, e a disposição de alguns campos é aproximada.

## 11. Estrutura do repositório

```text
.
├── README.md
├── TRIBOCONTATO_HIPOIDE.py            # o programa: modelo, interface, gráficos, glossário
├── SBP_2236-1.jpg                     # Figura 1
├── 20260922_123620.jpg                # Figura 2
├── Eloid_spiral_bevel_gear_cutting_sim360P_2.gif   # Figura 3
├── painel_geral_C3D.png               # Figura 4
├── painel_geral_C3D1.png              # Figura 5
├── flanco_hipoide_HYP1.png            # Figura 6
├── documentos/
│   ├── ENGRENAMENTOS_ESPIRAIS_HIPOIDES.docx
│   ├── MAIN_TRIBOSOFT.docx
│   └── MAIN_NOVO_v11.docx
├── android/                           # projeto do aplicativo Android
│   ├── GUIA_APK.txt
│   ├── gerar_tribo_android.py
│   └── ...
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
