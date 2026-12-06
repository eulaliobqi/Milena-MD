# CLAUDE.md — Milena-MD

> Baseado em `~/.claude/MODELO_CLAUDE.md`. Regras globais em `~/.claude/CLAUDE.md` e `~/.claude/metodologias.md`. Memória detalhada em `~/.claude/projects/C--Users-eulal--claude-projetos-Milena-MD/memory/` (índice `MEMORY.md`).

## 0. Instruções para o Claude

- Ler este arquivo e o `MEMORY.md` do projeto antes de agir; checar o fim de `md_triplicata_dn2954_gore12t_status.md` (pendências).
- Responder em português (pt-BR); comandos e nomes de arquivo em inglês.
- Repositório isolado: não ler nem escrever em outros projetos, exceto fato científico já verificado (citar a origem). `~/gromacs/tatiane-MD` (servidor) é referência para bugs de CHARMM36.
- Nada de `git push`/commit sem pedido explícito.

## 1. Estado atual (2026-12-06)

- **Fase:** concluída. Série trypsin×GORE12T (DN773, DN1441, DN1937, DN2954) encerrada. `novas-analises/` (DN2954 × GORE1-2T e × GORE1-2T(GGS)3): Bloco 1 (Boltz-2) e Bloco 2 (MD triplicata CHARMM36, 200 ns, pH 8,2, MM-GBSA) escritos em `novas-analises/artigo.md` e no `.docx`.
- **Git:** `main`, HEAD `5009d3d`, **4 commits à frente de `origin/main`** (`github.com/eulaliobqi/Milena-MD`, privado). Não versionados: `novas-analises/*/md/`, `resultados-milena/`, `resultados-milena.zip`.
- **Ambiente:** projeto transferido do notebook antigo; este PC (Windows 11, RTX 5070 Laptop 8 GB) **não tem** Nextflow nem GROMACS. Execução só no servidor `eulalio@200.235.143.10` (SSH não testado deste PC).
- **Próximo passo:** definido pelo usuário (revisão do texto ou nova análise). Perguntar sobre push dos 4 commits e versionar os `md/`.

## 2. Regra máxima

**Nunca inventar, supor ou extrapolar dados.** Todo número vem de arquivo do projeto, `.xvg`/CSV ou script; recomputar a partir do dado bruto antes de aceitar legenda herdada (já houve RMSF com `data[-5:]` herdado e pico no resíduo errado). Dado ausente = "não coletado ainda".

## 3. Contexto

- **Sistema:** tripsina digestiva de *Spodoptera* (isoformas DN773/DN1441/DN1937/DN2954, receptor cadeia A) × ligante GORE12T (75 aa, cadeia B) e, em `novas-analises/`, GORE1-2T (21 aa) e GORE1-2T(GGS)3 (75 aa).
- **Achado central da série:** o bolsão S1 nunca engaja o ligante em nenhuma isoforma. Ala217 do receptor é o hotspot MM-GBSA mais consistente nas 6 réplicas de DN2954 (ver memória de status).
- **Entregável:** `novas-analises/artigo.md` + `.docx`; `docs/metodologia_resultados_DN773-GORE12T.docx` (série).
- **Escopo do texto final:** só o método adotado, sem histórico de tentativas (o registro investigativo fica em `comparativo_vs_DN2954-GORE12T.md`).

## 4. Regras críticas

| Regra | Motivo |
|---|---|
| `screen -S <nome>` antes do Nextflow; nunca reusar nome de sessão existente | SIGTTOU mata background; sessões da triplicata já existem |
| `export PATH=$HOME/miniforge3/bin:$PATH` antes de `nextflow` em `screen ... bash -lc` | `bash -lc` não carrega o PATH do conda |
| `mamba`, nunca `conda` | resolver mais rápido |
| `gmx_mpi` + `mpirun -np 1` | `gmx` não existe no servidor |
| `git pull` no servidor antes de rodar | sincronizar o último fix |
| `bin/*.py` com bit executável (`git update-index --chmod=+x`) | NTFS não guarda +x; módulos chamam o script por nome |
| `--titration-state-method propka` | pdb2pqr 3.x |
| gmx_MMPBSA em `python=3.11` | 3.14 sem wheels |
| `.docx` do artigo: `build_artigo_docx.js` **seguido de** `swap_styles_from_reference.py` | sem o 2º passo os headings viram negrito comum |

## 5. Fluxo (15 processos, `main.nf`)

PREPARE_PH → PREPARE_COMPLEX → TOPOLOGY → BOX_SOLVATE_IONS → MINIMIZATION (2 estágios `steep`) → NVT → NPT → PRODUCTION → POSTPROCESS → ANALYSES → ANALYSES_TRIAD → STABILITY_FILTER → CLUSTERING → MMGBSA_ROBUST → MMGBSA_INTERPRET → PLOT. Ambientes: `md-gromacs` (`environment.yml`), `mmgbsa-env` (`environment-mmgbsa.yml`), `environment-interact.yml`.

## 6. Parâmetros

- Série antiga: AMBER99SB-ILDN + TIP3P, 100 ns, KCl 0,10 M, caixa cúbica 2,0 nm, 300 K, pH 8,2.
- `novas-analises/`: CHARMM36 (`charmm36-feb2026_cgenff-5.0`, só no servidor em `ff/`), TIP3P, 200 ns, triplicata, pose inicial Boltz-2 `model_0`.
- MM-GBSA: GB (igb=2), `PBRadii=7` para CHARMM36 (peptídeo só com aminoácidos padrão), decomposição por resíduo.
- Tríade DN2954: His79/Asp126/Ser222/Asp216 (convenção original, Boltz +34).
- **Limitações:** GORE1-2T curto (21 aa) tem conformação livre incerta (3 amostras Boltz-2 divergem, pLDDT<60); MM-GBSA GB sem entropia (Interaction Entropy como proxy).

## 7. Estrutura e execução

`main.nf`, `nextflow.config`, `conf/`, `modules/local/`, `bin/`, `assets/` (samplesheets), `data/`, `DN*-GORE12T/`, `novas-analises/{scripts,figuras,...}`, `docs/`.

```bash
cd ~/gromacs/Milena-MD && git pull origin main
screen -S <nome-novo>
nextflow run main.nf -profile local,conda --input assets/<samplesheet>.csv \
  --pH 8.2 --time_ns 200 --forcefield charmm36-feb2026_cgenff-5.0 \
  --forcefield_dir /home/eulalio/gromacs/Milena-MD/ff/charmm36-feb2026_cgenff-5.0.ff \
  --water tip3p -resume
```

## 8. Bugs conhecidos (detalhes em `charmm36_pipeline_fixes.md` e `metodologias.md`)

- `pdb2pqr` emite nomes AMBER (HID/HIE/CYX); `pdb2pqr_process.py` remapeia para HSD/HSE/CYS2.
- `topol.top` inclui a `.ff` por caminho relativo: todo módulo com `grompp`/gmx_MMPBSA precisa do link simbólico no seu work dir.
- `vdwtype=Cut-off` + `vdw-modifier=Force-switch`; minimização estágio 2 com `steep`, não `cg` (SETTLE).
- Nextflow: `cmd|cmd||echo` só testa o último exit code; `${...}` em `bash -c`/heredoc → exportar env var; `exit 0` no fallback com `errorStrategy 'ignore'`; `${...}` literal em comentário quebra a compilação; `join` por meta-map com chaves diferentes nunca casa (usar `meta.id`); `withName` dentro de `process{}`.

## 9. Fontes e pendências

| Fonte | Status |
|---|---|
| `novas-analises/artigo.md` / `.docx` | ✅ Blocos 1 e 2 completos |
| `novas-analises/*/md/` (figuras, `.xvg` brutos) | ✅ locais, não versionados |
| `resultados-milena/` + `.zip` | ✅ cópia de entrega, fora do git |
| `.xtc`/trajetórias, `ff/` | ❌ só no servidor |

**Pendências:** (1) decidir push dos 4 commits e versionar os `md/`; (2) testar SSH ao servidor deste PC; (3) apagar permissões antigas em `.claude/settings.local.json`; (4) pico N-terminal do RMSF de DN1937 (~1,6 nm) nunca investigado.
