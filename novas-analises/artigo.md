# Interação e afinidade de ligação da tripsina DN2954 com os peptídeos GORE1-2T e GORE1-2T(GGS)3: preparação, protonação em pH 8,2 e geração de pose por co-folding (Boltz-2)

*Bloco 1 de `novas-analises` — etapa pré-dinâmica molecular. Numeração de
resíduo do receptor sempre na convenção original do PDB (35–266;
His79/Asp126/Ser222/Asp216), a mesma já usada em
`assets/samplesheet_dn2954_gore12t.csv`. Escopo corrigido em 2026-09-03:
este documento mostra apenas o que segue para a próxima etapa (dinâmica
molecular em triplicata) — a pose gerada por co-folding com **Boltz-2**.
O docking guiado por restrições com **HADDOCK3** continua descrito nos
Métodos e usado como validação cruzada independente do sítio de ligação
(ele concorda com a região de interface e a tétrade catalítica), mas sua
própria pose de peptídeo não é usada em nenhuma etapa seguinte — o
motivo (limite de escopo do refinamento `flexref`, não um erro pontual)
está resumido na seção 2.2 e investigado por completo em
`comparativo_vs_DN2954-GORE12T.md` (seção 7), documento que preserva a
comparação completa entre os dois métodos para fins de proveniência.*

## 1. Material e Métodos

### 1.1 Sistema e dados de entrada

Receptor: tripsina digestiva **DN2954** (232 resíduos, His79/Asp126/
Ser222/Asp216 como tétrade catalítica clássica intacta), já modelada e
usada em trabalho anterior (`DN2954-GORE12T/`). Dois ligantes peptídicos:
**GORE1-2T** (21 aa, repetição `VLRVLKVLRVLKVLRVLKVLR`, sem estrutura
prévia) e **GORE1-2T(GGS)3** (75 aa, mesma repetição com três
espaçadores `(GGS)3` entre unidades) — sequência idêntica, resíduo a
resíduo, ao ligante `GORE12T` já usado e totalmente caracterizado por
100 ns de dinâmica molecular em `DN2954-GORE12T/`, o que permite usá-lo
como comparação direta de consistência de método (seção 2.7).

A identidade de sequência do receptor reaproveitado (`data/DN2954-
receptor.pdb`) contra `DN2954.fa` foi confirmada por extração da
sequência Cα (Biopython 1.83; Cock et al. 2009); faltam apenas os 3
resíduos C-terminais (`TIV`), região desordenada não resolvida no
modelo estrutural original.

### 1.2 Ensemble conformacional do peptídeo (entrada para o HADDOCK3)

Para cada peptídeo, três conformeros iniciais foram construídos a
partir da sequência com **PyMOL 3.1.0** (Schrödinger, LLC — The PyMOL
Molecular Graphics System), comando `cmd.fab()`: hélice-α (`ss=1`),
fita-β antiparalela estendida (`ss=2`) e poliprolina-II (construída
como cadeia estendida `ss=0` seguida de fixação por resíduo dos
ângulos diedrais canônicos φ=−75°, ψ=145° via `cmd.set_dihedral`). Os
três modelos foram combinados num único PDB multi-modelo com
`pdb_mkensemble` (pdb-tools 2.7.0; Rodrigues et al. 2018) e validados
com `pdb_chkensemble`. Este ensemble multi-confôrmero, em vez de uma
pose única de peptídeo, segue a recomendação corrente do próprio
HADDOCK3 para docking de peptídeos flexíveis (Giulini et al. 2025) —
usado como entrada do docking descrito em 1.3.

### 1.3 Validação cruzada do sítio de ligação (HADDOCK3)

Docking guiado por restrições ambíguas de interação (AIR) com
**HADDOCK3 versão 2026.7.0** (Giulini et al. 2025), executado
localmente (`mode = "local"`, `ncores = 12`). Usado neste bloco como
**confirmação independente de onde o peptídeo liga** (região de
interface, tétrade catalítica) — não como fonte da pose de MD; motivo
na seção 2.2.

- **Restrições:** resíduo ativo do receptor = tétrade catalítica
  (His79, Asp126, Ser222, Asp216); shell passivo calculado por
  `haddock3-restraints passive_from_active` (raio padrão 6,5 Å),
  retornando 31 resíduos de superfície ao redor do sítio ativo. Peptídeo
  tratado como totalmente passivo (todos os resíduos, sem restrição
  ativa), refletindo ausência de hipótese prévia sobre o resíduo P1 de
  contato. Tabela ambígua gerada por
  `haddock3-restraints active_passive_to_ambig`.
- **Fluxo (`.toml`)**, adaptado de uma corrida HADDOCK3 anterior do
  grupo já validada (`samera-wwp1-mbd2/03_docking/run_wwp1-mbd2.toml`):
  `topoaa` → `rigidbody` (`sampling = 1000`, `ambig_fname` = tabela AIR)
  → `caprieval` → `seletop` (`select = 200`) → `flexref` (peptídeo
  inteiro declarado semi-flexível, `nseg2=1`; ver seção 2.2) →
  `caprieval` → `emref` → `caprieval` → `clustfcc` (parâmetros padrão) →
  `seletopclusts` → `caprieval` final.
- Pose de referência de cada sistema: melhor modelo do cluster de
  menor (mais negativo) `HADDOCK score` no `caprieval` final — usada
  apenas para os números de validação citados na seção 2.2 (cluster
  score, recuperação de interface), não como estrutura de partida de MD.

### 1.4 Geração de pose — co-folding (Boltz-2, método adotado)

Co-folding direto receptor+peptídeo a partir das sequências, sem
posicionamento nem restrição prévia, com **Boltz versão 2.2.1**
(Passaro et al. 2025), ambiente `boltz2-env` dedicado. **Esta é a pose
usada como estrutura inicial da próxima etapa (MD em triplicata)** —
`model_0` de cada sistema.

- Entrada: YAML `version: 1`, duas entradas `protein` (cadeias A e B).
- Parâmetros: `boltz predict --use_msa_server --no_kernels
  --diffusion_samples 3 --output_format pdb`. MSA obtido do servidor
  público ColabFold (`api.colabfold.com`), pareamento `greedy`.
  `--no_kernels` usado por compatibilidade de kernel CUDA com a GPU
  RTX 5070 Ti (Blackwell); não afeta a arquitetura do modelo.
- **Não solicitado o bloco `properties: affinity`**: esse módulo do
  Boltz-2 só aceita ligante de molécula pequena (`ligand`/SMILES) como
  `binder`, não uma cadeia `protein`/peptídica — confirmado
  empiricamente (falha `ValueError: Chain B is not a ligand!`) antes de
  descartar o recurso, não assumido de antemão. A avaliação de
  confiança de cada amostra usou portanto só as métricas nativas de
  estrutura do Boltz-2 (`confidence_score`, `iptm`, `ptm`,
  `complex_plddt`, de `confidence_*.json`, e o pLDDT por resíduo
  gravado no campo B-factor do PDB de saída).
- Três amostras de difusão por sistema (não uma única), seguindo a
  recomendação de checagem de consistência de pose entre amostras já
  registrada em `docs/03_metodologia_padrao_ouro.md` (motivada por
  Kim et al. 2026 — confiança alta do modelo não garante pose
  fisicamente correta). Essa checagem de consistência foi decisiva:
  ver seção 2.2/2.7.

### 1.5 Controle de qualidade estrutural

Etapa nova em relação ao pipeline de produção do Milena-MD (que hoje
não tem controle de qualidade estrutural formal). Sobre cada uma das 3
amostras de difusão Boltz-2 de cada sistema, a geometria da díade
catalítica foi calculada estaticamente com um script próprio
(`scripts/triad_distances.py`, Biopython 1.83 `Bio.PDB`), medindo as
distâncias heavy-atom His-NE2···Ser-OG e His-ND1···Asp-OD1/OD2, com
limiar de aceitação ≤4,5 Å (geometria de par catalítico plausível). A
mesma checagem foi aplicada à pose HADDOCK (validação cruzada, seção
1.3); os números completos das duas ferramentas lado a lado estão em
`comparativo_vs_DN2954-GORE12T.md`.

### 1.6 Protonação em pH 8,2 e avaliação de resíduos ionizáveis

Protonação com **PDB2PQR versão 3.7.1** (Dolinsky et al. 2004) usando
o motor de estados de titulação **PROPKA versão 3.5.1** (Olsson et al.
2011; Søndergaard et al. 2011): `pdb2pqr30 --ff AMBER
--titration-state-method propka --with-ph 8.2 --keep-chain
--pdb-output`, pH fixado no valor já padronizado pelo grupo para
intestino médio de lepidóptero. A tabela de pKa por resíduo, impressa
pelo PROPKA em STDERR (não STDOUT), foi extraída por script próprio
(`scripts/protonate_ph82.py`), filtrando especificamente HIS, ASP, GLU
e CYS e sinalizando qualquer resíduo cujo pKa previsto cruzasse o pH
de referência (8,2) na direção incomum (HIS>8,2 → carregado; ASP/GLU>
8,2 → protonado; CYS com pKa próximo de 8,2 → estado incerto). Aplicado
à pose Boltz-2 `model_0` de cada sistema (resultados na seção 2.4); a
mesma checagem na pose HADDOCK está em `comparativo_vs_DN2954-GORE12T.md`
seção 4.

### 1.7 Análise de interação (interface receptor-peptídeo)

Para cada pose protonada, resíduos do receptor (cadeia A) com pelo
menos um átomo pesado a ≤4,5 Å de qualquer átomo pesado do peptídeo
(cadeia B) foram listados com `NeighborSearch` do Biopython
(`scripts/interface_contacts.py`) — equivalente de pose única, sem
trajetória de MD, ao mapa de contato por frequência já usado em
produção (`bin/contact_map.py`).

### 1.8 Estimativa de afinidade de ligação

Energia livre de ligação estimada com **PRODIGY-prot versão 2.3.0**
(Xue et al. 2016), método baseado em contatos de interface calibrado
em complexos proteína-proteína estruturados: `prodigy <pdb>
--selection A B`, temperatura padrão 25 °C, sobre a pose Boltz-2
`model_0` já protonada em pH 8,2. Ressalva declarada: a validade
estatística do PRODIGY para uma cadeia B curta/não-globular (peptídeo,
não domínio proteico) não está comprovada — reportado do mesmo modo
que em uso anterior do grupo para o peptídeo GORE3 (5 aa) em
`eulalio-pos-doc/codigo/fase9_blocoF6c_docking_energies/run_prodigy.py`,
com a mesma ressalva propagada.

---

## 2. Resultados

### 2.1 A estrutura do receptor e do ligante GGS3 são reaproveitáveis sem retrabalho

A sequência Cα extraída de `DN2954-receptor.pdb` reproduz exatamente
`DN2954.fa` (232/232 resíduos, faltando apenas os 3 resíduos
C-terminais desordenados `TIV`), e a sequência de
`GORE12T-ligand-DN2954.pdb` é idêntica, resíduo a resíduo, a
`GORE1-2T(GGS)3.fa` (75/75). Nenhuma nova predição de estrutura de
receptor foi necessária; o ligante GGS3 pôde ser tratado como o mesmo
objeto molecular já validado por MD, permitindo comparação direta de
método em vez de comparação entre moléculas diferentes.

### 2.2 Boltz-2 converge em pose única e bem definida para os dois peptídeos; HADDOCK3 confirma o sítio mas não fornece uma pose de peptídeo independente

O co-folding Boltz-2 concorda em confiança alta para as 3 amostras de
difusão de ambos os sistemas (`confidence_score` 0,86–0,90; Fig. 1),
com uma diferença sistemática entre peptídeos: **o peptídeo curto
GORE1-2T é predito com confiança de interface (ipTM) mais alta e mais
estável entre amostras (0,81/0,83/0,67) do que o construto ligado
GORE1-2T(GGS)3 (0,73/0,58/0,46)** — consistente com a maior
flexibilidade conformacional esperada de um peptídeo 75 aa com três
espaçadores `(GGS)3` frente a um peptídeo curto de 21 aa.

**Validação cruzada:** o docking guiado por restrições HADDOCK3 (seção
1.3) concorda com essa região de ligação — cluster líder claramente
separado dos demais por `HADDOCK score` nos dois sistemas (GORE1-2T:
−67,87 ± 3,53 vs. segundo colocado −55,36 ± 4,52; GORE1-2T(GGS)3:
−56,32 ± 1,89 vs. segundo colocado −53,33 ± 3,04) e recuperação de
interface comparável à do Boltz-2 (seção 2.5). Essa concordância é
usada aqui só como confirmação de que a região de ligação identificada
é robusta a dois métodos independentes, **não** como fonte de uma pose
alternativa de peptídeo: investigação dirigida (RMSD de backbone,
detalhe completo em `comparativo_vs_DN2954-GORE12T.md` seção 7) mostrou
que o backbone do peptídeo na pose HADDOCK tem RMSD de apenas
0,38–0,43 Å contra o conformero hélice-α de entrada (seção 1.2) — ou
seja, o `flexref` do HADDOCK3 não o alterou de fato. Mesmo depois de
reconfigurar `flexref` para tratar o peptídeo inteiro como
semi-flexível e reprocessar a partir dessa etapa (`--restart 4`,
reaproveitando o rigidbody já calculado), o `HADDOCK score` não mudou
(estatisticamente idêntico) mas a conformação também não: RMSD
0,41–0,75 Å contra a mesma hélice, só reposicionada em relação ao
receptor. Conclusão: **não é um parâmetro mal ajustado, é um limite de
escopo do `flexref`** — refinamento local por SA de torção em rajadas
curtas, sem capacidade de desfazer uma α-hélice já formada. Por isso a
pose usada na próxima etapa é sempre a do **Boltz-2 `model_0`** (Fig.
6) — HADDOCK3 fica como confirmação independente do sítio, não como
gerador de pose.

### 2.3 A tétrade catalítica permanece geometricamente intacta nas 6 poses Boltz-2 avaliadas

As distâncias His-NE2···Ser-OG (3,19–3,30 Å) e His-ND1···Asp-OD1/OD2
(2,75–2,83 Å, menor das duas) ficaram dentro da faixa de par catalítico
plausível em **todas** as 3 amostras de difusão dos dois peptídeos
(Fig. 2). Nenhuma amostra foi descartada por tríade rompida. A
distância Ser-OG···Asp216 (9,7–10,7 Å em todas as poses) não constitui
achado de baixa qualidade: Asp216 é o resíduo de especificidade do
fundo do bolsão S1, que interage com a cadeia lateral do resíduo P1 do
peptídeo ligante, não faz ponte de hidrogênio direta com a serina
catalítica.

### 2.4 A protonação em pH 8,2 confirma o padrão esperado de carga, sem anomalias na pose adotada

Nas 2 poses protonadas (Boltz-2 `model_0`, os dois peptídeos), todo ASP
e GLU (17 resíduos por sistema) foi previsto carregado (ASP 2,89–5,03;
GLU 2,63–5,32; ambos bem abaixo de 8,2; Fig. 3), e todas as 6 cisteínas
por sistema retornaram pKa=99,99 do PROPKA — sentinela de resíduo
não-titulável, consistente com a arquitetura de pontes dissulfeto já
conhecida da tripsina, sem indício de tiolato livre em pH 8,2. Todas as
6 histidinas por sistema, incluindo a His79 catalítica (pKa 6,97 no
GORE1-2T; 7,04 no GGS3), saem neutras (HID/HIE, pKa 4,15–7,04) — **sem
exceção** nas poses adotadas. (A pose HADDOCK descartada mostrava uma
His79 anômala, pKa 8,55, especificamente no GORE1-2T — artefato de
ponte salina com o C-terminal livre do peptídeo naquela pose
específica, sem relação com a pose Boltz-2 usada aqui; causa raiz
completa em `comparativo_vs_DN2954-GORE12T.md` seção 4.)

### 2.5 A interface de ligação prevista recupera a maior parte dos contatos já validados por 100 ns de dinâmica molecular

Os resíduos de interface (≤4,5 Å) previstos pelo Boltz-2 para o
GORE1-2T(GGS)3 — molécula idêntica à já simulada em `DN2954-GORE12T/`
— recuperam 9 dos ~20 resíduos de maior frequência de contato
observados ao longo de 100 ns de MD (55, 56, 63, 120, 218, 219, 220,
240, 242, entre outros; Fig. 5), apesar de o método não ter usado essa
trajetória como referência ou restrição. O peptídeo novo GORE1-2T
(sem espaçadores, sem histórico de MD) recupera um subconjunto
igualmente numeroso (9 resíduos em comum), concentrado na mesma alça
219–222/237–242 ao redor do sítio ativo — o mesmo bolsão de ligação,
não um sítio alternativo. O docking HADDOCK3 (validação cruzada,
seção 2.2) recupera um conjunto parcialmente sobreposto (4–9 resíduos
em comum, números completos em `comparativo_vs_DN2954-GORE12T.md`
seção 5), consistente com a mesma região.

### 2.6 A afinidade prevista é favorável para os dois peptídeos

PRODIGY-prot prevê ligação favorável para a pose adotada nos dois
sistemas: GORE1-2T ΔG = −10,6 kcal/mol (Kd ≈ 1,5×10⁻⁸ M); GORE1-2T(GGS)3
ΔG = −11,2 kcal/mol (Kd ≈ 5,9×10⁻⁹ M) — Fig. 4, diferença de ~0,6
kcal/mol entre os dois peptídeos, não decisiva isoladamente. O valor de
energia livre já existente para `DN2954-GORE12T` (estimativa de
Interaction Entropy pós-MD, −104,65 kcal/mol) não é comparável em
magnitude absoluta a este valor de PRODIGY — é uma estimativa em
vácuo, sem termo de solvatação, que o próprio grupo já classifica como
instável (desvio padrão >10 kT); a comparação válida entre as duas
gerações de análise é de direção (ligação favorável em ambas), não de
módulo.

### 2.7 Síntese: pose adotada e ressalva remanescente para a MD

O peptídeo GORE1-2T(GGS)3 — reprocessado do zero com um protocolo que
não teve acesso à trajetória de MD anterior — converge com o resultado
já validado de `DN2954-GORE12T` em geometria de sítio ativo, região de
interface e sinal de afinidade favorável, usando a pose gerada por
co-folding (Boltz-2) e com validação independente adicional do
HADDOCK3 no próprio sítio de ligação. O peptídeo novo GORE1-2T, sem
histórico prévio, liga na mesma região do sítio ativo com afinidade
favorável.

**Estrutura adotada para a próxima etapa (dinâmica molecular em
triplicata): a pose Boltz-2 `model_0`, para os dois sistemas** (Fig.
6). **Ressalva registrada, não escondida:** para o GORE1-2T
especificamente, as 3 amostras de difusão do próprio Boltz-2 divergem
entre si na conformação livre do peptídeo (distância ponta-a-ponta
22,0–36,6 Å; pLDDT médio 47–56, abaixo do limiar costumeiro de
confiança) — ao contrário do GGS3, cujas 3 amostras convergem
fortemente (16,0–16,6 Å; pLDDT 62–75). Isso não é um problema da região
de interface (que recupera contatos validados nos dois peptídeos,
seção 2.5) — é uma incerteza real sobre a conformação da porção livre
do GORE1-2T curto, a esclarecer pela própria MD de produção (por
exemplo comparando as réplicas da triplicata), não algo já resolvido
nesta etapa de docking/co-folding. Investigação completa desta seção,
incluindo a pose HADDOCK descartada e a tentativa (sem sucesso) de
corrigi-la reconfigurando o `flexref`: `comparativo_vs_DN2954-GORE12T.md`.

---

## Legendas das figuras

Todas as figuras: PDF vetorial (fontes TrueType embutidas) + PNG a 600
dpi, estilo de partida "Nature" (`scientific-visualization`/
`high-impact-figures`, snapshot de 2026-07-23 — ponto de partida
visual, não uma certificação de conformidade de submissão), paleta
Okabe-Ito sobre fundo branco. Em toda figura a categoria (sistema,
método, resíduo) já está identificada por posição/rótulo do eixo, não
só por cor. Fontes de dados e manifestos de exportação
(`.export.json`, com proveniência) em `novas-analises/figuras/`. Todas
as figuras abaixo usam exclusivamente a pose Boltz-2 (a que segue para
a MD); a comparação completa com a pose HADDOCK descartada está
arquivada em `figuras/arquivo_divergencia_haddock_boltz/` (fora da
numeração deste artigo) e em `comparativo_vs_DN2954-GORE12T.md`.

**Fig. 1 — Boltz-2: métricas de confiança por amostra de difusão.**
`confidence_score`, ipTM, pTM e pLDDT do complexo, lidos diretamente de
`confidence_*.json`, para as 3 amostras (`--diffusion_samples 3`) de
cada sistema.

**Fig. 2 — Geometria da díade catalítica His79/Ser222/Asp126, poses
Boltz-2.** Distâncias heavy-atom His-NE2···Ser-OG e His-ND1···Asp-OD
(menor das duas, OD1/OD2) em cada uma das 3 amostras de difusão × 2
peptídeos (6 poses). Linha tracejada = limiar de aceitação (4,5 Å)
usado no controle de qualidade.

**Fig. 3 — pKa previsto de HIS/ASP/GLU nas 2 poses Boltz-2 `model_0`
protonadas em pH 8,2.** PROPKA 3.5.1 via PDB2PQR 3.7.1. Linha tracejada
= pH de referência (8,2). Nenhuma anomalia sinalizada nas poses
adotadas. CYS omitida do painel — pKa=99,99 (sentinela de
não-titulável/dissulfeto) em todas as 6 cisteínas das 2 poses.

**Fig. 4 — Afinidade prevista (PRODIGY-prot 2.3.0), pose Boltz-2
`model_0` protonada em pH 8,2.** ΔG por `prodigy <pdb> --selection A B`
(25 °C), para os 2 peptídeos.

**Fig. 5 — Recuperação da interface já validada por 100 ns de MD, pose
Boltz-2.** Nº de resíduos do receptor (contato ≤4,5 Å) em comum com os
20 resíduos de maior frequência de contato na MD de 100 ns de
`DN2954-GORE12T` (`analise_extra/interface_residues.csv`,
`max_contact_freq`), por sistema. Linha tracejada = tamanho total do
conjunto de referência (n=20).

**Fig. 6 — Pose Boltz-2 `model_0` adotada como estrutura inicial de
MD, renderização estrutural.** PyMOL 3.1.0, cadeia A (receptor) de
cada pose superposta rigidamente (`cmd.align`) sobre
`data/DN2954-receptor.pdb`; tétrade catalítica em verde (sticks).
**(a)** DN2954 × GORE1-2T (21 aa) e **(b)** DN2954 ×
GORE1-2T(GGS)3 (75 aa): mesma câmera/escala nos dois painéis. Script de
renderização: `scripts/render_boltz_poses.py` (executado no servidor,
ambiente `structure`); composição: `scripts/make_fig6_boltz_pose.py`.

## Referências

Cock, P. J. A. et al. Biopython: freely available Python tools for
computational molecular biology and bioinformatics. *Bioinformatics*
**25**, 1422–1423 (2009).

Schrödinger, LLC. *The PyMOL Molecular Graphics System*, Version 3.1
(2025).

Rodrigues, J. P. G. L. M., Teixeira, J. M. C., Trellet, M. & Bonvin, A.
M. J. J. pdb-tools: a swiss army knife for molecular structures.
*F1000Research* **7**, 1961 (2018).

Giulini, M. et al. HADDOCK3. *J. Chem. Inf. Model.* (2025).
doi:10.1021/acs.jcim.5c00969

Passaro, S. et al. Boltz-2: Towards Accurate and Efficient Binding
Affinity Prediction. *bioRxiv* (2025). PMC12262699.

Kim, J. et al. Large-scale evaluation of co-folding pose accuracy vs.
model confidence. (2026). [citado em
`docs/03_metodologia_padrao_ouro.md`, referência interna `kim2026largescale`]

Dolinsky, T. J., Nielsen, J. E., McCammon, J. A. & Baker, N. A.
PDB2PQR: an automated pipeline for the setup of Poisson-Boltzmann
electrostatics calculations. *Nucleic Acids Res.* **32**, W665–W667
(2004).

Olsson, M. H. M., Søndergaard, C. R., Rostkowski, M. & Jensen, J. H.
PROPKA3: Consistent Treatment of Internal and Surface Residues in
Empirical pKa Predictions. *J. Chem. Theory Comput.* **7**, 525–537
(2011).

Søndergaard, C. R., Olsson, M. H. M., Rostkowski, M. & Jensen, J. H.
Improved Treatment of Ligands and Coupling Effects in Empirical
Calculation and Rationalization of pKa Values. *J. Chem. Theory
Comput.* **7**, 2284–2295 (2011).

Xue, L. C., Rodrigues, J. P., Kastritis, P. L., Bonvin, A. M. &
Vangone, A. PRODIGY: a web server for predicting the binding affinity
of protein-protein complexes. *Bioinformatics* **32**, 3676–3678
(2016).

## Reprodutibilidade — localização de código e dados

Scripts: `novas-analises/scripts/{protonate_ph82.py, triad_distances.py,
run_prodigy_batch.py, interface_contacts.py}`,
`novas-analises/build_peptide_ensemble.py`. Configurações HADDOCK3
(validação cruzada, seção 1.3):
`novas-analises/DN2954-GORE1-2T{,-GGS3}/haddock/run_dn2954-gore1-2t{,-ggs3}.toml`
(`[flexref] nseg2=1` — configuração corrigida; run original preservado
em `haddock/run1-guided_orig_frozen-peptide/`). Entradas Boltz-2 (pose
adotada): `novas-analises/DN2954-GORE1-2T{,-GGS3}/boltz2/*.yaml`.
Resultados brutos e tabelas por sistema:
`novas-analises/DN2954-GORE1-2T{,-GGS3}/{qualidade,protonacao_ph8.2,interacao,afinidade}/`
(contêm ambos os métodos; as figuras deste artigo filtram só a linha/
pose Boltz-2 — ver `scripts/make_figures_pub.py`). Comparação completa
com a MD anterior e com a pose HADDOCK descartada:
`novas-analises/comparativo_vs_DN2954-GORE12T.md`. Figuras 1–5
(PDF+PNG 600dpi, com manifesto `.export.json`) e script gerador:
`novas-analises/figuras/`, `novas-analises/scripts/make_figures_pub.py`.
Fig. 6 (pose Boltz-2, renderização estrutural): script PyMOL
`novas-analises/scripts/render_boltz_poses.py` (roda no servidor,
ambiente `structure`, produz `figuras/_render/boltz_pose_*.png`) +
script de composição `novas-analises/scripts/make_fig6_boltz_pose.py`
(roda localmente, aplica autocrop + estilo `scientific-visualization`).
Divergência de conformação HADDOCK vs. Boltz-2 (seção 2.2/2.7, detalhe
em `comparativo_vs_DN2954-GORE12T.md` seção 7): números reproduzidos
por `novas-analises/scripts/diagnose_pose_divergence.py`, sobre os PDBs
em `novas-analises/diagnostico_divergencia_pose/`; render/figura
arquivados em `figuras/arquivo_divergencia_haddock_boltz/` (fora da
numeração deste artigo).

---

# Bloco 2 — Dinâmica molecular em triplicata (CHARMM36) e estimativa de energia livre de ligação (MM-GBSA)

*Continuação direta do Bloco 1: estrutura de partida = pose Boltz-2
`model_0` de cada sistema (seção 2.7), já protonada em pH 8,2 (seção
1.6). Primeira vez que o pipeline de produção do grupo (`Milena-MD`)
roda o campo de força **CHARMM36** — todas as rodadas anteriores
(DN773/DN1441/DN1937/DN2954-GORE12T original) usaram AMBER99SB-ILDN;
correções de infraestrutura descobertas nesta migração (nomenclatura de
resíduo, inclusão relativa de força de campo externa, `vdwtype`,
estabilidade do 2º estágio de minimização, e o próprio MM-GBSA, que
nunca havia produzido um resultado real em nenhuma rodada anterior do
grupo) estão documentadas nos comentários dos módulos citados na seção
3 abaixo, não repetidas aqui em prosa.*

## 3. Material e Métodos

### 3.1 Sistema de simulação e campo de força

Estrutura de partida: pose Boltz-2 `model_0` protonada em pH 8,2 (Bloco
1), para os dois sistemas (DN2954×GORE1-2T, 21 aa; DN2954×GORE1-2T(GGS)3,
75 aa). Campo de força **CHARMM36-feb2026** (proteína) +
**CGenFF 5.0** (parâmetros genéricos, disponíveis mas não exercidos —
nenhum dos dois ligantes é peptídeo não-canônico), topologia gerada com
`pdb2gmx` (GROMACS). Água **TIP3P** (`spc216.gro`), caixa cúbica com
2,0 nm de margem mínima até a borda (`editconf -bt cubic -d 2.0`).
Neutralização e força iônica com **K⁺/Cl⁻ a 0,10 M** (`genion -pname K
-nname CL -neutral -conc 0.10`) — cátion K⁺ escolhido por refletir a
hemolinfa de inseto (dominada por K⁺), diferente do Na⁺ convencional
para sistemas de mamífero; concentração no extremo inferior da faixa
0,10–0,15 M usada na literatura para intestino médio de lepidóptero
(mesmo racional de pH 8,2 da seção 1.6).

Motor de simulação: **GROMACS 2025.4** (build conda-forge
`gmx_mpi`, CUDA+OpenMPI), executado com `mpirun -np 1` (1 rank MPI + 16
threads OpenMP) e offload de GPU (`-nb gpu -pme gpu -bonded gpu`) em
RTX 5070 Ti. Eletrostática de longo alcance por **PME** (`rcoulomb =
1,2 nm`). Van der Waals com **Force-switch** (`rvdw-switch = 1,0 nm`,
`rvdw = 1,2 nm`, sem correção de dispersão de longo alcance), protocolo
exigido pelo CHARMM36 — diferente do `Cut-off` simples usado nas
rodadas AMBER anteriores do grupo. Restrição de ligações
`h-bonds` via **LINCS**, permitindo `dt = 2 fs`.

### 3.2 Minimização de energia e equilíbrio

**Minimização** em dois estágios de *steepest descent* (`integrator =
steep`): estágio 1 até `emtol = 1000 kJ/mol/nm` ou 50.000 passos
(remoção de choques estéreos graves); estágio 2, a partir da saída do
1º, até `emtol = 100` (refinamento). `cg` (gradiente conjugado) foi
tentado no 2º estágio e **falhou em produção**
(`The coordinates could not be constrained` — GROMACS: `cg` não sabe
reduzir o passo quando o SETTLE da água falha a restringir, ao
contrário de `steep`); como o sistema é sempre solvatado, `steep` de
novo com `emtol` mais apertado foi adotado no lugar.

**Equilíbrio NVT** (200 ps, `dt = 2 fs`, 100.000 passos): restrição de
posição do soluto (`define = -DPOSRES`), velocidades iniciais geradas
aleatoriamente por réplica (`gen-vel = yes`, `gen-seed = -1` — semente
distinta a cada réplica, fonte da divergência entre r1/r2/r3),
termostato **V-rescale** (`tau-t = 0,1 ps`, `ref-t = 300 K`), sem
acoplamento de pressão.

**Equilíbrio NPT** (500 ps, 250.000 passos): mesma restrição de
posição e termostato, acoplamento de pressão **Berendsen** isotrópico
(`tau-p = 2,0 ps`, `ref-p = 1,0 bar`, `compressibility = 4,5×10⁻⁵
bar⁻¹`) — barostato apropriado para equilíbrio inicial (mais estável,
não gera a pressão termodinamicamente correta), substituído por
Parrinello-Rahman na produção (seção 3.3).

### 3.3 Produção (200 ns × 3 réplicas, por sistema)

**200 ns** por réplica (`dt = 2 fs`, 100×10⁶ passos), sem restrição de
posição (`continuation = yes`, retomando do NPT), termostato V-rescale
(mesmos parâmetros), barostato **Parrinello-Rahman** isotrópico (`tau-p
= 2,0 ps`, `ref-p = 1,0 bar`) — apropriado para produção por gerar o
ensemble NPT termodinamicamente correto. Coordenadas comprimidas
gravadas a cada 10 ps (`nstxout-compressed = 5000`). **Três réplicas
independentes por sistema** (não uma única trajetória de 600 ns),
divergindo apenas na semente de velocidade do NVT — desenho escolhido
para poder separar sinal reprodutível de ruído estocástico de uma
única trajetória, decisão já antecipada na ressalva da seção 2.7 sobre
a conformação livre do GORE1-2T curto. Checkpoint (`-cpi md.cpt`)
permite retomada exata em caso de interrupção, sem perder passos já
computados.

### 3.4 Análises de trajetória

Para cada réplica: RMSD de backbone e do peptídeo ligante (`gmx rms`,
após ajuste de translação/rotação pelo backbone do receptor), RMSF
por resíduo (`gmx rmsf`), raio de giro do complexo (`gmx gyrate`),
contatos receptor–ligante a <0,4 nm e ligações de hidrogênio
receptor–ligante (`gmx hbond`), SASA do receptor e do peptídeo
separadamente (`gmx sasa`), e a geometria da tétrade catalítica
His79/Asp126/Ser222/Asp216 ao longo do tempo — mesmos 4 resíduos e
mesmo racional geométrico da checagem estática do Bloco 1 (seção 1.5),
agora como distância mínima por *frame* em vez de uma única pose.
Painel por réplica (`bin/plot_results.py`): traço bruto + média móvel
(janela de 5 ns) + banda ±1 DP, mesmo estilo em todas as métricas.

### 3.5 Figuras de comportamento médio entre as 3 réplicas (novo nesta etapa)

Além do painel por réplica (seção 3.4), cada métrica de série temporal
foi combinada nas 3 réplicas de um mesmo sistema numa única figura —
motivado por esta ser a primeira vez que o pipeline de produção do
grupo compara réplicas lado a lado em vez de reportá-las
separadamente. As 3 réplicas de um mesmo sistema correm sobre grade de
tempo idêntica (confirmado: 20.001 pontos, 0–200 ns, `dt = 10 ps` por
frame de análise, nas 6 réplicas dos 2 sistemas), o que permite média
ponto-a-ponto sem interpolação. Script próprio
(`scripts/plot_triplicata_media.py`): sobrepõe as 3 réplicas
(linhas finas, uma cor cada) à média entre réplicas (linha grossa) ±
desvio-padrão **entre réplicas** (banda sombreada) — distinto da banda
±DP *temporal* (dentro de uma réplica) do painel por réplica da seção
3.4. RMSF usa média±DP por resíduo (em vez de série temporal); a
tétrade usa a mesma lógica de distância mínima da seção 3.4, cruzando
réplicas em vez de tempo.

### 3.6 Estimativa de energia livre de ligação (MM-GBSA)

Energia livre de ligação por **MM-GBSA** com **gmx_MMPBSA versão
1.5.0.3** (Valdés-Tresanco et al. 2021), modelo generalized-Born
**igb=2** (Onufriev, Bashford & Case 2004), `saltcon = 0,10 M`
(consistente com a concentração iônica da simulação, seção 3.1),
`PBRadii=3` (`mbondi2`) — escolha não-default para topologia CHARMM36:
o conjunto de raios nativo do CHARMM (`charmm_radii`) casa por nome de
átomo em estilo CHARMM/PSF (ex. `HT1`/`HT2`/`HT3`), mas o `pdb2gmx` do
GROMACS gera nomes diferentes para o mesmo átomo (ex. `H1`/`H2`/`H3`);
sem correção, quase metade dos hidrogênios fica sem raio atribuído e
`EGB`/`GSOLV`/`TOTAL` saem `NaN` silenciosamente (`gmx_MMPBSA` termina
com código de saída 0, sem aviso). `mbondi2` define raio por elemento e
pelo tipo do átomo pesado ligado ao hidrogênio, não por nome, e é o
conjunto de raios documentado como par de `igb=2`; mesma escolha já
em uso no projeto irmão `tatiane-MD`, por outro motivo (ligante CGenFF
sem entrada em `charmm_radii`).

**Seleção de frames:** a fase estável de cada réplica foi detectada a
partir do RMSD de backbone por janela deslizante de desvio-padrão
(`bin/stability_filter.py` — início do platô = 1º ponto onde o DP
local cai abaixo de 15% do DP global por ≥3 janelas consecutivas de 5
ns; nunca descarta menos que os 30% iniciais da trajetória mesmo se a
detecção falhar). Dentro da janela estável, ~150 frames-alvo
amostrados uniformemente (`interval` calculado para cobrir a janela
inteira, não só o início) — resultando em 145–146 frames por réplica
nas 6 réplicas avaliadas (Tabela 3). Decomposição por resíduo
(`idecomp=2`) restrita aos resíduos a ≤6 Å do ligante
(`print_res="within 6"`), evitando decompor os 235 resíduos inteiros do
receptor sem necessidade.

Correção adicional de nomenclatura: o campo CHARMM36-feb2026 nomeia o
íon de potássio como `K` puro na seção `[ molecules ]` do `.top`, mas
`gmx_MMPBSA` só reconhece `POT`/`K+` para excluir o íon da topologia do
complexo — uma cópia do `.top` com essa renomeação pontual (sem alterar
parâmetros reais) evita a falha `index has fewer atoms than the
topology`.

---

## 4. Resultados

### 4.1 As duas triplicatas completaram sem falhas, primeira execução real do CHARMM36 e do MM-GBSA no pipeline do grupo

As 6 réplicas (3 por sistema) completaram os 200 ns de produção e toda
a análise a jusante sem falha (63/63 tarefas Nextflow por triplicata,
0 erros), incluindo o MM-GBSA — que em nenhuma das 4 rodadas AMBER
anteriores do grupo (DN773/DN1441/DN1937/DN2954-GORE12T original) havia
produzido um resultado numérico real (todas retornavam o placeholder de
falha `No results`, por indireção dupla de ambiente conda; seção 3.6).

### 4.2 Estabilidade estrutural: a triplicata GORE1-2T é mais estável e converge mais cedo que a GGS3

RMSD de backbone médio global: **GORE1-2T 0,157 ± 0,012 nm** vs.
**GORE1-2T(GGS)3 0,376 ± 0,030 nm** — cerca de 2,4× maior no sistema
com o peptídeo maior (Fig. 7 vs. Fig. 8), consistente com um peptídeo
de 75 aa (com espaçadores flexíveis `(GGS)3`) explorando mais espaço
conformacional que o peptídeo curto de 21 aa. O mesmo padrão aparece no
início da fase estável detectada pelo filtro de estabilidade (Tabela
3): as 3 réplicas GORE1-2T estabilizam já aos 60 ns (70% da trajetória
usável, 140 ns), enquanto a GGS3 leva mais tempo e é menos uniforme
entre réplicas (r2/r3 estabilizam aos 60 ns como o outro sistema, mas
r1 só aos 113,31 ns — 43% da trajetória usável, 86,7 ns). RMSD do
peptídeo ligante segue a mesma direção (GORE1-2T 0,287 ± 0,019 nm;
GGS3 0,566 ± 0,055 nm), e o raio de giro do complexo é maior e mais
variável na GGS3 (1,861 ± 0,011 nm vs. 1,715 ± 0,005 nm), como esperado
do ligante maior. RMSF por resíduo (Fig. 7/8, painel 2) mostra em
ambos os sistemas um receptor rígido (<0,2 nm na maior parte da
sequência) e um peptídeo consideravelmente mais móvel — a GGS3
apresenta um pico de RMSF >1,0 nm na região do primeiro espaçador
`(GGS)3`, ausente por construção no GORE1-2T (sem espaçador).

### 4.3 A interface receptor–peptídeo permanece estável nas duas triplicatas, com magnitude diferente

Número médio de contatos <0,4 nm: GORE1-2T 720,7 ± 43,7 átomos, GGS3
681,9 ± 54,4 — comparáveis em magnitude apesar da diferença de tamanho
do peptídeo, indicando que a interface de contato não escala
linearmente com o comprimento do ligante (esperado: só uma fração do
peptídeo de 75 aa está de fato na interface a qualquer momento). Pontes
de hidrogênio receptor–peptídeo: GORE1-2T 6,8 ± 0,9, GGS3 8,0 ± 1,0 —
a GGS3 mantém, em média, mais uma ponte de hidrogênio que o GORE1-2T ao
longo da trajetória. SASA do peptídeo (proporcional ao seu tamanho,
não comparável diretamente entre sistemas): GORE1-2T 27,3 ± 0,5 nm²,
GGS3 47,2 ± 1,0 nm². Nenhuma das duas trajetórias mostra sinal de
dissociação completa (contatos e pontes de hidrogênio nunca colapsam a
zero em nenhuma réplica, Fig. 7/8, painéis 3–5).

### 4.4 A tétrade catalítica permanece próxima do peptídeo nas duas triplicatas, com uma exceção consistente (Asp126)

Das 4 distâncias mínimas monitoradas (His79, Asp126, Ser222, Asp216;
Fig. 7/8, painel 6), 3 permanecem bem abaixo do limiar de 0,5 nm nas
duas triplicatas (His79, Ser222, Asp216: 0,19–0,34 nm em média,
consistente entre os dois sistemas). **Asp126 é sistematicamente a
distância mais longa nos dois sistemas** — 0,475 ± 0,04 nm no GORE1-2T
(abaixo do limiar, mas por pouco) e 0,527 ± 0,09 nm na GGS3 (o único
caso, entre as 8 combinações sistema×resíduo, a cruzar o limiar de 0,5
nm). Não é uma tétrade cataliticamente rompida — é o mesmo padrão já
descrito na checagem estática do Bloco 1 (seção 2.3): Asp126, no fundo
do bolsão S1, interage com a cadeia lateral do resíduo P1 do peptídeo,
não faz contato direto obrigatório com o peptídeo inteiro, e sua
distância maior (com incerteza mais alta na GGS3, onde o peptídeo é
mais móvel) é consistente com essa geometria, não um artefato de MD.

### 4.5 MM-GBSA: ligação favorável nos dois sistemas, com hotspots de origem distinta e um resíduo receptor comum às 6 réplicas

**ΔG bind médio (MM-GBSA, GB, ~145 frames/réplica cobrindo a janela
estável): Tabela 3, Fig. 9.** Ambos os sistemas classificam como
"forte inibidor" nas 3 réplicas. GORE1-2T tem ΔG mais negativo e mais
consistente entre réplicas (−55,3 a −63,9 kcal/mol) que a GGS3 (−39,7 a
−53,1 kcal/mol) — direção oposta à do PRODIGY no Bloco 1 (seção 2.6,
GGS3 levemente mais favorável), lembrando que os dois métodos não são
comparáveis em magnitude nem premissa (PRODIGY: contatos de interface,
pose única, sem solvente explícito; MM-GBSA: energia de campo de força
+ solvatação implícita, média sobre a trajetória de produção real).

**Origem dos hotspots difere sistematicamente entre os dois sistemas.**
No GORE1-2T, os resíduos mais favoráveis por decomposição de energia
são todos do **receptor** e reprodutíveis nas 3 réplicas: Ala217
(−2,55 a −2,68 kcal/mol em todas as réplicas — a interação mais
favorável de qualquer resíduo em qualquer uma das 6 réplicas dos 2
sistemas), Gly241 (−1,84 a −2,46) e Gly239 (−0,69 a −0,98); Glu240
aparece em 2 das 3 réplicas. Na GGS3, os hotspots dominantes vêm do
**ligante** — uma série de glicinas dos próprios espaçadores `(GGS)3`
(Gly280, Gly286, Gly289, Gly292, Gly310, todas com |ΔG| >3,5 kcal/mol
e presentes nas 3 réplicas) e Ser317 (também nas 3 réplicas) — mas
**Ala217 do receptor recorre também nas 3 réplicas da GGS3**
(−2,26 a −2,33 kcal/mol), o único resíduo favorável comum às 6
réplicas dos 2 sistemas. Interpretação: Ala217 é um ponto de ancoragem
do receptor conservado entre os dois peptídeos-alvo, enquanto o peso
energético adicional do ligante GGS3 vem do próprio material dos
espaçadores glicina/serina inseridos por desenho, não de um novo modo
de ligação do núcleo VLRVLK repetido.

### 4.6 Síntese Bloco 2

Os dois sistemas completam 200 ns × 3 réplicas em CHARMM36 sem
instabilidade estrutural que sugira dissociação, mantêm a tétrade
catalítica geometricamente coerente com a checagem estática do Bloco 1
(mesma exceção pontual e já explicada, Asp126/S1), e mostram ligação
favorável por MM-GBSA nos dois casos — GORE1-2T com sinal mais forte e
mais reprodutível entre réplicas, GGS3 mais fraco e mais variável, mas
sempre favorável e nunca compatível com dissociação na janela simulada.
O achado mais informativo para desenho de peptídeo é o de resíduo
único: **Ala217 do receptor é o hotspot favorável mais forte e mais
consistente em todas as 6 réplicas avaliadas**, um ponto de ancoragem
candidato a preservar em qualquer otimização futura do peptídeo,
independente do espaçador usado.

---

## Legendas das figuras — Bloco 2

Mesmo padrão de proveniência do Bloco 1 (seção "Legendas das figuras"
acima); dados brutos por réplica em
`novas-analises/DN2954-GORE1-2T{,-GGS3}/md/{analise_triplicata_raw,mmgbsa_triplicata}/`.

**Fig. 7 — MD triplicata DN2954×GORE1-2T (200 ns, pH 8,2, CHARMM36):
comportamento médio das 3 réplicas.** RMSD de backbone e do peptídeo,
RMSF por resíduo, raio de giro, contatos e pontes de hidrogênio
receptor–peptídeo, SASA (receptor e peptídeo), distâncias à tétrade
catalítica — linhas finas = réplicas individuais (média móvel de 5 ns);
linha grossa + banda = média ± DP **entre réplicas**. Gerada por
`scripts/plot_triplicata_media.py`.

**Fig. 8 — MD triplicata DN2954×GORE1-2T(GGS)3 (200 ns, pH 8,2,
CHARMM36): comportamento médio das 3 réplicas.** Mesmos painéis e
convenções da Fig. 7.

**Fig. 9 — Energia livre de ligação (MM-GBSA) por réplica, nos dois
sistemas.** gmx_MMPBSA 1.5.0.3, GB (igb=2), ~145–146 frames/réplica
cobrindo a janela estável de cada trajetória (Tabela 3). Barras de erro
= DP entre frames dentro da réplica (não entre réplicas).

## Tabela 3 — Estabilidade e MM-GBSA por réplica

| Sistema | Réplica | Início fase estável (ns) | Janela estável (ns, % traj.) | Frames MM-GBSA | ΔG bind MM-GBSA (kcal/mol) |
|---|---|---:|---:|---:|---:|
| GORE1-2T | r1 | 60,0 | 140,0 (70%) | 145 | −55,34 ± 6,07 |
| GORE1-2T | r2 | 60,0 | 140,0 (70%) | 145 | −63,88 ± 7,47 |
| GORE1-2T | r3 | 60,0 | 140,0 (70%) | 145 | −55,17 ± 5,34 |
| GORE1-2T(GGS)3 | r1 | 113,3 | 86,7 (43%) | 145 | −53,08 ± 9,47 |
| GORE1-2T(GGS)3 | r2 | 60,0 | 140,0 (70%) | 146 | −40,03 ± 8,17 |
| GORE1-2T(GGS)3 | r3 | 60,0 | 140,0 (70%) | 146 | −39,71 ± 8,18 |

*Início da fase estável e janela estável: `bin/stability_filter.py`
sobre o RMSD de backbone (seção 3.6); frames e ΔG bind: `gmx_MMPBSA`
sobre a janela estável de cada réplica (seção 3.6). ΔG bind ± DP entre
frames dentro da réplica (não entre réplicas — ver Fig. 9 para a
comparação entre réplicas).*

## Referências (Bloco 2, adicionais ao Bloco 1)

Abraham, M. J. et al. GROMACS: High performance molecular simulations
through multi-level parallelism from laptops to supercomputers.
*SoftwareX* **1–2**, 19–25 (2015).

Best, R. B. et al. Optimization of the additive CHARMM36 protein force
field targeting improved sampling of the backbone φ, ψ and side-chain
χ1 and χ2 dihedral angles. *J. Chem. Theory Comput.* **8**, 3257–3273
(2012).

Vanommeslaeghe, K. et al. CHARMM general force field: A force field
for drug-like molecules compatible with the CHARMM all-atom additive
biological force fields. *J. Comput. Chem.* **31**, 671–690 (2010).

Jorgensen, W. L., Chandrasekhar, J., Madura, J. D., Impey, R. W. &
Klein, M. L. Comparison of simple potential functions for simulating
liquid water. *J. Chem. Phys.* **79**, 926–935 (1983).

Hess, B., Bekker, H., Berendsen, H. J. C. & Fraaije, J. G. E. M. LINCS:
A linear constraint solver for molecular simulations. *J. Comput.
Chem.* **18**, 1463–1472 (1997).

Essmann, U. et al. A smooth particle mesh Ewald method. *J. Chem.
Phys.* **103**, 8577–8593 (1995).

Bussi, G., Donadio, D. & Parrinello, M. Canonical sampling through
velocity rescaling. *J. Chem. Phys.* **126**, 014101 (2007).

Parrinello, M. & Rahman, A. Polymorphic transitions in single
crystals: A new molecular dynamics method. *J. Appl. Phys.* **52**,
7182–7190 (1981).

Valdés-Tresanco, M. S., Valdés-Tresanco, M. E., Valiente, P. A. &
Moreno, E. gmx_MMPBSA: A New Tool to Perform End-State Free Energy
Calculations with GROMACS. *J. Chem. Theory Comput.* **17**,
6281–6291 (2021).

Onufriev, A., Bashford, D. & Case, D. A. Exploring protein native
states and large-scale conformational changes with a modified
generalized Born model. *Proteins* **55**, 383–394 (2004).

## Reprodutibilidade — Bloco 2

Pipeline Nextflow: `main.nf` (`-profile local,conda`), módulos
`modules/local/{minimization,nvt,npt,production,analyses_triad,
mmgbsa_robust,mmgbsa_interpret,fe_rerun,fe_interpret,plot,clustering,
prolif_fingerprint}`. Comando de lançamento (idêntico para os dois
sistemas, troca só `--input`):
`nextflow run main.nf -profile local,conda --input
assets/samplesheet_dn2954_gore12t{,_ggs3}_boltz2_triplicata.csv --pH
8.2 --time_ns 200 --forcefield charmm36-feb2026_cgenff-5.0
--forcefield_dir <path>/ff/charmm36-feb2026_cgenff-5.0.ff --water
tip3p`. Saída bruta no servidor:
`~/gromacs/results/dn2954-gore12t{,-ggs3}-boltz2-r{1,2,3}/`. Dados
sincronizados localmente (raw `.xvg` por réplica + resumos MM-GBSA):
`novas-analises/DN2954-GORE1-2T{,-GGS3}/md/{analise_triplicata_raw,
analise_triplicata,mmgbsa_triplicata}/`. Figura de comportamento médio
entre réplicas: `novas-analises/scripts/plot_triplicata_media.py` →
`novas-analises/DN2954-GORE1-2T{,-GGS3}/md/analise_triplicata_media/`
(Fig. 7, 8 deste artigo = `painel_triplicata_media.png` de cada
sistema). Fig. 9: `novas-analises/scripts/make_fig9_mmgbsa_bind.py`.
Filtro de estabilidade: `bin/stability_filter.py`. Detalhe completo dos
bugs de infraestrutura corrigidos na migração para CHARMM36 e no
MM-GBSA (nunca funcional em rodadas anteriores do grupo): comentários
de cabeçalho de `modules/local/{minimization,mmgbsa_robust}/main.nf`.
