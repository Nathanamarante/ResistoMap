# ResistoMap

**Rastreio de genes de resistência a antimicrobianos em 716 genomas públicos de *Salmonella enterica* do Brasil.**

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Google%20Colab-F37626?logo=jupyter&logoColor=white)
![BLAST+](https://img.shields.io/badge/BLAST%2B-2.12.0-005571)
![Status](https://img.shields.io/badge/status-descontinuado%2C%20reescrita%20planejada-lightgrey)

🇬🇧 [Read in English](README.md)

> **Leia isto primeiro.** Este projeto foi **descontinuado** e este repositório não será mais atualizado. Ele é
> a **versão da disciplina**, mantida pública como registro de onde o trabalho começou. Roda de ponta a ponta no
> Google Drive do autor e os números abaixo são os números que ele produziu — mas vários estão errados, e a
> seção [Problemas conhecidos](#problemas-conhecidos) diz quais, por quê e de quanto é o erro. A análise será
> reescrita do zero no [ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr); em dezembro de 2026 essa reescrita ainda não começou.

---

## Sumário

- [O que o projeto faz](#o-que-o-projeto-faz)
- [O que há neste repositório](#o-que-há-neste-repositório)
- [Dados](#dados)
- [Método, como foi implementado](#método-como-foi-implementado)
- [Resultados, como foram produzidos](#resultados-como-foram-produzidos)
- [Problemas conhecidos](#problemas-conhecidos)
- [Como reproduzir](#como-reproduzir)
- [O que a reescrita vai mudar](#o-que-a-reescrita-vai-mudar)
- [Disciplina, autoria e créditos](#disciplina-autoria-e-créditos)
- [Referências](#referências)
- [Licença e termos dos dados](#licença-e-termos-dos-dados)

---

## O que o projeto faz

A resistência antimicrobiana (AMR) é um problema de saúde pública hoje acompanhado por vigilância genômica:
bases públicas guardam dezenas de milhares de genomas bacterianos montados com seus metadados, e os genes de
resistência que eles carregam podem ser lidos diretamente da sequência. *Salmonella enterica* é uma das
principais causas de doença transmitida por alimentos no mundo, e o Brasil contribui com um número
considerável de isolados de avicultura, carne, água e origem clínica.

O projeto faz uma pergunta estreita a esses dados:

> Entre os genomas montados de *S. enterica* depositados a partir do Brasil, quais determinantes de
> resistência estão presentes, com que frequência, e isolados de fontes diferentes carregam quantidades
> diferentes deles?

Isso é feito em um único notebook que não baixa nada em tempo de execução: ele lê uma coorte fixa de
montagens, calcula métricas de qualidade de assembly, aplica critérios de inclusão, rastreia cada genoma por
BLASTn local contra um subconjunto das sequências de referência do CARD, monta uma matriz de presença/ausência
genomas × genes e roda estatística descritiva, uma comparação não paramétrica entre grupos, agrupamento por
índice de Jaccard, uma rede de coocorrência e um PCA.

Foi escrito como projeto final de uma disciplina de pós-graduação e é mantido nesse escopo de propósito. **Não
é** uma ferramenta validada de genotipagem de AMR — para isso, use
[AMRFinderPlus](https://github.com/ncbi/amr), [ResFinder](https://cge.food.dtu.dk/services/ResFinder/) ou
[RGI](https://github.com/arpcard/rgi).

---

## O que há neste repositório

```
ResistoMap/
├── ResistoMap.ipynb                  # o projeto inteiro: 84 células, em português, escrito para o Colab
├── README.md / README.pt.md          # este arquivo
└── Data/ResistoMap/
    ├── CARD Dataset (Referência)/
    │   ├── [ARO_*]-*.fasta                   # 8 downloads avulsos do CARD (6 entradas ARO)
    │   └── Metadados CARD final/
    │       └── metadados_card_final.csv      # 13 entradas ARO: família, classe de droga, mecanismo
    └── NCBI Salmonella Enterica/data_arquivos/
        ├── GCA_*_genomic.fna                 # 389 das 774 montagens baixadas
        ├── data_summary.tsv                  # relatório de assemblies do NCBI Datasets (4.561 linhas)
        ├── 2_inclusão_exclusão/              # os 716 genomas aprovados, com metadados
        ├── 3_padronizacao/                   # nomes de táxon padronizados
        ├── 5_remoção_duplicatas/             # coorte após remoção de duplicatas (nenhuma foi encontrada)
        ├── 6_genes_resistencia/              # 8.557 hits de BLASTn que passaram nos filtros
        ├── 8_analises_estatisticas/          # matriz de coocorrência de Jaccard (33 × 33)
        ├── 9_analises_avancadas/             # tabela de classificação MDR
        └── 10_visualizacao_resultados/       # 4 figuras de saída
```

Tabelas intermediárias que o notebook grava no Drive mas que nunca foram versionadas: as métricas de QC, a
padronização de fonte de isolamento, a matriz de presença/ausência, a tabela de prevalência e as coordenadas
do PCA. As duas entradas sem as quais o pipeline não roda — a exportação de isolados do NCBI Pathogen
Detection e os arquivos completos do CARD (`nucleotide_fasta_protein_homolog_model.fasta` e `aro_index.tsv`) —
também **não** estão no repositório. Veja [Como reproduzir](#como-reproduzir).

---

## Dados

| Fonte | O que foi usado | Onde entra |
|---|---|---|
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) | exportação do navegador de isolados, 4.783 registros brasileiros de *S. enterica*: BioSample, accession da montagem, sorovar, local, fonte de isolamento, data de criação e os genótipos de AMR do próprio NCBI | definição da coorte e todos os metadados |
| [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) | 774 montagens de genoma (FASTA) desses registros | QC de assembly e alvo do BLAST |
| [CARD](https://card.mcmaster.ca/) | `aro_index.tsv` + o FASTA de nucleotídeos do modelo de homólogo proteico, filtrado para as 75 sequências anotadas para *Salmonella* | conjunto de consulta do BLAST e anotação dos genes |

A coorte foi congelada em novembro de 2026. Nem as versões dos bancos nem a data da exportação estão
registradas no código — um dos problemas listados abaixo.

**Por que só *S. enterica*, e só o Brasil.** A descrição do repositório anunciava uma comparação entre
*S. enterica* e *S. bongori*; essa comparação nunca foi implementada. A coorte implementada é só de
*S. enterica* do Brasil. *S. bongori* tem duas ordens de grandeza menos genomas públicos, e uma comparação
justa exigiria um desenho amostral que o projeto da disciplina não teve tempo de fazer.

---

## Método, como foi implementado

```
exportação de isolados do NCBI (4.783)      CARD (modelo de homólogo proteico)
            │                                          │
            │  774 montagens baixadas                  │  filtrar para sequências anotadas
            ▼                                          ▼  para Salmonella → 75 sequências
   QC de assembly a partir do FASTA                    │
   (contigs, tamanho, N50, GC, Ns)                     │
            │                                          │
            ▼                                          │
   critérios de inclusão ─► 716 genomas ─────────► BLASTn, genoma a genoma
            │                                     ≥95% identidade, ≥90% cobertura
            │                                          │
            │                                          ▼
            │                                   8.557 hits aprovados
            │                                          │
            └──────────────┬───────────────────────────┘
                           ▼
          matriz de presença/ausência 716 × 43
                           │
   ┌───────────────┬───────┴────────┬──────────────────┐
   ▼               ▼                ▼                  ▼
prevalência   Kruskal–Wallis    coocorrência        PCA sobre a
 por gene     por fonte de       de Jaccard         matriz binária
              isolamento        + agrupamento
```

**Critérios obrigatórios (todos exigidos).** Grupo de organismo contendo *Salmonella enterica*; local
contendo Brasil; tamanho total entre 3,5 e 6,0 Mb; ao menos um contig. **Critérios de qualidade (também todos
exigidos).** N50 ≥ 50 kb; menos de 500 contigs; menos de 1.000 bases ambíguas. Duplicatas seriam resolvidas
por BioSample, mantendo a montagem de melhor N50 e contagem de contigs — nesta coorte nenhuma foi encontrada.

774 montagens → 774 passaram nos critérios obrigatórios → 716 passaram nos de qualidade. Essa é a coorte usada
em tudo o que vem abaixo.

**Rastreio.** Para cada um dos 716 genomas, um banco BLAST é construído a partir da montagem e as 75
sequências do CARD são consultadas contra ele; os hits são mantidos com ≥95% de identidade e ≥90% de cobertura
da consulta. Um hit é registrado como presença daquela sequência de referência naquele genoma. Hits múltiplos
da mesma sequência em um genoma viram 1.

---

## Resultados, como foram produzidos

| | |
|---|---|
| Genomas rastreados | 716 |
| Hits de BLASTn aprovados nos filtros | 8.557 |
| Sequências de referência distintas detectadas | 43 |
| Sequências de referência por genoma | média 10,1, mediana 9, intervalo 4–24 |
| Isolados sem nenhum determinante não intrínseco | 338 de 716 |

![As 20 sequências de referência mais prevalentes](Data/ResistoMap/NCBI%20Salmonella%20Enterica/data_arquivos/10_visualizacao_resultados/prevalencia_barras_genes.png)

A figura também é a ilustração mais clara do que está errado na análise. As oito barras do topo —
`AAC(6')-Iaa`, `AAC(6')-Iy`, `sdiA`, `MdtK`, `mdsA`, `golS`, `mdsB`, `mdsC` — são genes **intrínsecos
cromossômicos** de *S. enterica*: um sistema de efluxo e seus reguladores. Encontrá-los em ~100% dos genomas
de *Salmonella* é o resultado esperado, não um achado, e eles respondem por 8 dos 10,1 "genes de resistência
por genoma". As quatro barras `aadA2x` de altura idêntica são **um** locus casado por quatro alelos, e o mesmo
vale para as seis barras `TEM-*` visíveis (são nove nos dados, todas atingindo os mesmos 71 genomas).

Abaixo do bloco intrínseco, os determinantes adquiridos que o rastreio detectou, por número de genomas:
`FosA7` 229 (32,0%), `CMY-23` 187 (26,1%), o grupo `aadA` 91 (12,7%), o grupo `TEM` 71 (9,9%), `QnrB5` 52
(7,3%), o grupo `CTX-M` 31 (4,3%) e, em um dígito, `dfrA8` (12), o grupo `MCR-1` (10) e `AAC(6')-Ib` (7).

**Comparação entre grupos.** Contando as sequências de referência por genoma nas seis categorias padronizadas
de fonte de isolamento, um teste de Kruskal–Wallis rejeita a igualdade das distribuições (H = 115,9,
p = 2,3 × 10⁻²³, n = 716). Alimento (carne e processados) teve a maior média (12,3, n = 55) e os isolados
clínicos a menor (8,1, n = 112). Duas coisas limitam o que isso pode significar: a contagem é dominada por
genes intrínsecos, então compara mais conteúdo genômico do que resistência, e 433 dos 716 genomas caem na
categoria `Outros/Desconhecido` (problema 8). Precisa ser refeito só com determinantes adquiridos e só com os
isolados classificados.

**Multirresistência.** O notebook reporta 0% de MDR em uma célula e 100% na seguinte. Os dois são artefatos.
Veja o problema 5.

Há três outras figuras versionadas — um dendrograma de 100 genomas amostrados, uma distribuição geográfica e
uma tendência temporal. As duas últimas se apoiam em metadados fracos demais para sustentá-las (problemas 6 e
7) e ficam apenas como registro do que foi produzido.

---

## Problemas conhecidos

Foram encontrados auditando as saídas versionadas contra as chamadas do próprio AMRFinderPlus do NCBI, que
viajam na mesma exportação de isolados (coluna `AMR genotypes`, preenchida para 675 dos 716 genomas). Nada
aqui é hipotético: cada item é reproduzível a partir dos arquivos deste repositório.

**1. Genes intrínsecos são contados como resistência.** Oito dos 10,1 determinantes médios por genoma são
genes cromossômicos que toda *S. enterica* carrega. Qualquer afirmação sobre "carga de AMR" baseada na
contagem bruta é, em boa parte, uma afirmação sobre o genoma central de *Salmonella*. Intrínsecos e adquiridos
precisam ser separados antes de qualquer contagem ser reportada.

**2. Alelos de um gene são contados como genes diferentes.** Os 43 "genes distintos" colapsam em no máximo
**19** padrões distintos de detecção. Nove alelos de `blaTEM` casam exatamente com os mesmos 71 genomas;
quatro alelos de `aadA` com os mesmos 91; quatro de `blaCTX-M` com os mesmos 31; três de `mcr-1` com os mesmos
10; outros cinco de `blaCTX-M` com os mesmos 2. É preciso deduplicar para uma chamada por locus.

**3. Os nomes dos alelos estão errados.** A 95% de identidade, o BLAST não separa alelos que diferem por
poucas bases, então reporta a sequência de referência de maior escore. Comparado ao AMRFinderPlus nas mesmas
montagens: `CMY-23` é `blaCMY-2` (187 genomas nos dois), `CTX-M-4/5/6/7` é `blaCTX-M-2` (31 nos dois), `QnrB5`
é `qnrB19` (52 nos dois), `MCR-1.6/1.19/1.23` é `mcr-1.1` (10 nos dois) e `aadA21–24` é `aadA1`/`aadA2`. As
*famílias* de genes estão certas; os nomes de alelo em todas as tabelas e figuras, não.

**4. O conjunto de consulta é pequeno demais, e a maior parte da resistência fica invisível.** Restringir o
CARD às suas 75 sequências anotadas para *Salmonella* deixa de fora os determinantes móveis que de fato
circulam. Medido no nível de família de genes contra as chamadas do AMRFinderPlus para os mesmos 675 genomas,
este rastreio recupera **692 de 2.064 determinantes adquiridos — 33,5%**. As maiores perdas: `tet(A)` em 296
genomas, o grupo `sul` em 334, `aph(3'')-Ib` em 79, `aph(6)-Id` em 78, `tet(B)` em 62, o grupo `dfrA` em 82,
`floR` em 37 — nenhum deles é sequer procurado. 338 genomas saem deste rastreio sem nenhum determinante
adquirido. Destes, o AMRFinderPlus também não encontra nenhum em 251 — aí o rastreio está certo —, encontra
pelo menos um em 46 e não tem entrada em `AMR genotypes` para os 41 restantes, que portanto não podem ser
conferidos.

**5. Os dois números de multirresistência são artefatos.** O mapa de classes de droga é indexado por uma
coluna `fasta_header` que não bate com os nomes das colunas da matriz, então todo gene cai em
`Outros/Desconhecido`: o `classificacao_mdr.csv` versionado tem `N_Classes_Resistentes = 1` para os 716
genomas e o gráfico de prevalência por classe é uma única barra em 100%. A célula seguinte reindexa o mapa
pelo accession ARO, o que funciona, mas aí conta todas as classes de todos os genes — inclusive o sistema de
efluxo intrínseco, que sozinho cobre várias classes — e devolve MDR = 100%. Nem 0% nem 100% devem ser citados.
Um número defensável exige corrigir antes os problemas 1, 2 e 4, e uma definição explícita de MDR (três ou
mais classes, só determinantes adquiridos, seguindo
[Magiorakos *et al.*, 2012](https://doi.org/10.1111/j.1469-0691.2011.03570.x)).

**6. "Year" não é o ano de isolamento.** São os quatro primeiros caracteres da `Create date` do registro no
NCBI, isto é, quando o registro entrou na base. A figura temporal mostra atividade de depósito, não AMR ao
longo do tempo.

**7. A análise geográfica se apoia em 18% da coorte.** 589 dos 716 registros trazem apenas `Brazil` como
local; os 127 restantes trazem texto livre que nunca foi normalizado (`Brazil:Sao Paulo, Sao Paulo`,
`Brazil: Sao Paulo` e `Brazil:Sao Paulo` são três valores distintos na tabela). Conclusões por estado — por
exemplo, que Goiás tem a maior média de genes — vêm de poucos registros cada e devem ser removidas, não
refeitas.

**8. A comparação por fonte está 60% sem classificação.** A padronização da fonte de isolamento mapeia o texto
livre do NCBI em seis categorias por meio de uma tabela de correspondência escrita à mão. O que não está na
tabela cai em `Outros/Desconhecido`, e é aí que ficam **433 dos 716 genomas** — mais do que as cinco categorias
nomeadas somadas. O teste de Kruskal–Wallis roda sobre as seis, de modo que o maior grupo dele é justamente o
que não tem significado. O teste precisa ser refeito só com os isolados classificados, e a tabela de
correspondência precisa ser estendida até que a fatia sem classificação seja pequena o bastante para relatar.

**9. Genótipo não é fenótipo.** Nenhum dado de teste de sensibilidade é usado em lugar algum. A presença de um
gene é uma afirmação sobre sequência, não sobre o isolado ser resistente no laboratório, muito menos no
paciente.

**10. Não roda a partir de um clone.** Todos os caminhos são caminhos absolutos do Google Drive; várias células
estão desativadas por `'''`, o que também quebra o *Executar tudo*; 389 das 716 montagens e nenhuma das duas
tabelas de entrada necessárias estão no repositório; nenhum arquivo de ambiente fixa versão alguma, e as
versões de BLAST e do CARD usadas não ficaram registradas. A célula de "auditoria de reprodutibilidade" no fim
só verifica que os arquivos existem no Drive do autor — ela não pode falhar para mais ninguém, e passar nela
não significa nada.

---

## Como reproduzir

O notebook como está versionado não roda fora do Drive do autor. Para refazer a análise seriam necessários:

1. `NCBI dataset isolates.csv` — a exportação do navegador de isolados do NCBI Pathogen Detection, filtrada
   para *Salmonella enterica*, local Brasil.
2. As montagens desses registros, pelo NCBI Datasets (389 das 716 estão em `Data/`).
3. `aro_index.tsv` e `nucleotide_fasta_protein_homolog_model.fasta` do CARD, em
   <https://card.mcmaster.ca/download>, mais o `referencia_card_salmonella.csv` derivado que a primeira seção
   do notebook, hoje desativada, constrói.
4. BLAST+ (`apt-get install ncbi-blast+`; 2.12.0 na execução original) e Python 3.13, o runtime do Colab na
   época, com Biopython, pandas,
   numpy, scipy, matplotlib, seaborn, networkx e scikit-learn.
5. Todo caminho `/content/drive/MyDrive/Colab Notebooks/ResistoMap/...` reescrito para um caminho local.

Conte com algumas horas de BLAST para 716 genomas em uma máquina só.

---

## O que a reescrita vai mudar

Este repositório foi descontinuado. A análise será reescrita do zero no
[ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr), como pipeline reprodutível construído marco a marco. Em dezembro de 2026 esse trabalho
ainda não começou. O desenho planejado para ele:

- **AMRFinderPlus como chamador**, com o Reference Gene Catalog e a opção `--organism Salmonella`, para que a
  nomenclatura de alelos, as mutações pontuais e a distinção entre intrínseco e adquirido venham de uma fonte
  curada, e não de um limiar de identidade do BLAST. O rastreio por BLAST será mantido como segundo método
  independente, e a concordância entre os dois será relatada como resultado por si só.
- **Nextflow + contêineres**, com toda ferramenta e toda versão de banco fixadas e registradas no manifesto da
  execução.
- **Coorte declarada**: data da exportação, filtros e lista de accessions versionados no repositório, com os
  dados baixados pelo pipeline em vez de versionados.
- **Testes e integração contínua**, com uma coorte de teste pequena que roda em minutos.
- **Decisões de análise nomeadas**: só adquiridos nas contagens, uma chamada por locus, definição explícita de
  MDR, data de coleta em vez de data de criação, e local normalizado ou descartado.

---

## Disciplina, autoria e créditos

Projeto final de **Ambientes de Computação**, disciplina de pós-graduação do Programa de Bioinformática da
Universidade Federal de Minas Gerais (UFMG), cursada como aluno não regular em setembro e outubro de 2026.

Todos os commits deste repositório foram feitos por **Nathan Bryce Amarante de Sá**
([@Nathanamarante](https://github.com/Nathanamarante)) — biomédico, mestrando em Bioinformática na UFMG.

---

## Referências

- Feldgarden M. *et al.* (2021) AMRFinderPlus and the Reference Gene Catalog facilitate examination of the
  genomic links among antimicrobial resistance, stress response, and virulence. *Scientific Reports* 11:12728.
  <https://doi.org/10.1038/s41598-021-91456-0>
- Alcock B. P. *et al.* (2023) CARD 2023: expanded curation, support for machine learning, and resistome
  prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research* 51:D690–D699.
  <https://doi.org/10.1093/nar/gkac920>
- Camacho C. *et al.* (2009) BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
  <https://doi.org/10.1186/1471-2105-10-421>
- Cock P. J. A. *et al.* (2009) Biopython: freely available Python tools for computational molecular biology
  and bioinformatics. *Bioinformatics* 25:1422–1423. <https://doi.org/10.1093/bioinformatics/btp163>
- Magiorakos A.-P. *et al.* (2012) Multidrug-resistant, extensively drug-resistant and pandrug-resistant
  bacteria: an international expert proposal for interim standard definitions for acquired resistance.
  *Clinical Microbiology and Infection* 18:268–281. <https://doi.org/10.1111/j.1469-0691.2011.03570.x>
- NCBI Pathogen Detection. <https://www.ncbi.nlm.nih.gov/pathogens/>

---

## Licença e termos dos dados

Nenhum arquivo de licença foi adicionado ainda, então vale o direito autoral padrão: o código pode ser lido,
mas não reutilizado.

Os dados redistribuídos aqui não são do autor: as montagens e os metadados de isolados vêm do NCBI, e as
sequências de referência e a tabela de metadados derivada vêm do CARD, que distribui seus dados sob
[termos próprios](https://card.mcmaster.ca/about). Ambos estão citados acima.
