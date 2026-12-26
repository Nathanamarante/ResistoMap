# ResistoMap

**Rastreio por BLASTn de genes de resistência a antimicrobianos em 716 montagens públicas de genomas de *Salmonella enterica* do Brasil.**

![Python](https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Google%20Colab-F37626?logo=jupyter&logoColor=white)
![BLAST+](https://img.shields.io/badge/BLAST%2B-2.12.0-005571)
![Status](https://img.shields.io/badge/status-descontinuado%2C%20reescrita%20em%20andamento-lightgrey)

🇬🇧 [Read in English](README.md)

> **Leia isto primeiro.** Este projeto foi **descontinuado** e este repositório não será mais atualizado. Ele é
> a **versão da disciplina**, mantida pública como registro de onde o trabalho começou. A análise está
> sendo reescrita do zero no [ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr); em dezembro de
> 2026, esse trabalho está em andamento e nenhum código dele foi publicado ainda.
>
> **Como esta página está organizada.** [Método](#método-como-foi-implementado) e
> [Resultados](#resultados-como-o-notebook-relata) descrevem o que o `ResistoMap.ipynb` faz e o que as saídas
> salvas nele mostram. Eles não corrigem nada, e vários desses resultados estão errados. A maior parte disso
> foi constatada em uma revisão feita em dezembro de 2026, que **não faz parte do notebook** e tem seção
> própria:
> [Problemas conhecidos](#problemas-conhecidos-revisão-de-dezembro-de-2026).
>
> **Ferramentas.** A única ferramenta de busca de sequências que este projeto executa é o NCBI BLAST+
> (`makeblastdb` e `blastn`). Nenhuma ferramenta dedicada à identificação de genes de resistência foi usada:
> nem AMRFinderPlus, nem ResFinder, nem RGI.

---

## Sumário

- [O que o projeto faz](#o-que-o-projeto-faz)
- [O que há neste repositório](#o-que-há-neste-repositório)
- [Dados](#dados)
- [Método, como foi implementado](#método-como-foi-implementado)
- [Resultados, como o notebook relata](#resultados-como-o-notebook-relata)
- [Problemas conhecidos (revisão de dezembro de 2026)](#problemas-conhecidos-revisão-de-dezembro-de-2026)
- [Como reproduzir](#como-reproduzir)
- [O que a reescrita vai mudar](#o-que-a-reescrita-vai-mudar)
- [Disciplina, autoria e créditos](#disciplina-autoria-e-créditos)
- [Referências](#referências)
- [Licença e termos dos dados](#licença-e-termos-dos-dados)

---

## O que o projeto faz

A resistência a antimicrobianos (AMR) é acompanhada rotineiramente por vigilância genômica: bancos públicos
guardam grandes volumes de genomas bacterianos montados, com seus metadados, e os genes de resistência que
eles carregam podem ser lidos na sequência. A *Salmonella enterica* é uma das principais causas de doença
transmitida por alimentos no mundo. A exportação de isolados da qual este projeto parte tem 4.783 registros,
todos do grupo de organismo *Salmonella enterica* e, nas palavras do notebook, do Brasil.

O projeto faz uma pergunta bem delimitada a esses dados públicos:

> Entre as montagens públicas de genomas de isolados brasileiros de *S. enterica*, quais determinantes de
> resistência estão presentes, com que frequência, e isolados de fontes diferentes carregam números diferentes
> deles?

Tudo está em um único notebook Jupyter escrito para o Google Colab. Ele lê montagens de genomas e arquivos
de referência que já estavam no Google Drive (não tem etapa de download; diz de quais bancos os dados vieram,
mas não as datas, os filtros nem uma lista de acessos) e, em seguida:

1. calcula métricas de montagem a partir de cada arquivo FASTA e aplica critérios de inclusão e de qualidade;
2. padroniza o nome do táxon e a fonte de isolamento;
3. rastreia cada genoma com uma busca BLASTn local, usando 75 sequências de referência do CARD como consulta;
4. monta uma matriz de presença/ausência genoma × sequência de referência;
5. roda estatística descritiva, uma comparação de Kruskal–Wallis entre fontes de isolamento, uma análise de
   coocorrência por Jaccard, uma classificação de multirresistência, uma PCA e um conjunto de gráficos.

Foi escrito como projeto final de uma disciplina de pós-graduação e é mantido nesse escopo. **Não** é um
método validado de genotipagem de AMR. Para isso existem ferramentas dedicadas
([AMRFinderPlus](https://github.com/ncbi/amr), [ResFinder](https://cge.food.dtu.dk/services/ResFinder/),
[RGI](https://github.com/arpcard/rgi)); nenhuma delas foi usada aqui.

O README original deste repositório (novembro de 2026, substituído em dezembro de 2026) anunciava, entre
outras coisas que nunca foram implementadas, a detecção com o AMRFinderPlus como método principal e uma
comparação entre *S. enterica* e *S. bongori*. O notebook não contém nenhuma das duas.

---

## O que há neste repositório

```
ResistoMap/
├── ResistoMap.ipynb                  # o projeto inteiro: 84 células (33 de código), em português, para o Colab
├── README.md / README.pt.md          # este arquivo
├── audit/
│   ├── check_readme_numbers.py       # script da revisão, escrito em dezembro de 2026 (só biblioteca padrão)
│   └── output.txt                    # o que esse script imprime
└── Data/ResistoMap/
    ├── CARD Dataset (Referência)/    # versionado: sobras de uma primeira abordagem, lidas só por células desativadas
    │   ├── [ARO_*]-*.fasta                   # 8 downloads de genes individuais do CARD (6 acessos ARO)
    │   ├── Metadados CARD final/
    │   │   └── metadados_card_final.csv      # 13 linhas, 7 acessos ARO
    │   └── Cruzamento de IDs extraídos/      # só mantém a pasta; no Drive, guardava os arquivos do CARD usados no BLAST
    └── NCBI Salmonella Enterica/data_arquivos/
        ├── GCA_*_genomic.fna                 # 389 montagens: 362 das 716 da coorte e 27 reprovadas no QC
        ├── data_summary.tsv                  # tabela do NCBI Datasets, 4.561 montagens (nunca lida pelo notebook)
        ├── 2_inclusão_exclusão/              # os 716 genomas aprovados nos critérios, com metadados
        ├── 3_padronizacao/                   # a mesma tabela após padronizar o nome do táxon
        ├── 5_remoção_duplicatas/             # a mesma tabela após padronizar a fonte e checar duplicatas
        ├── 6_genes_resistencia/              # as 8.557 linhas de BLASTn que passaram nos filtros
        ├── 8_analises_estatisticas/          # matriz de coocorrência de Jaccard (33 × 33)
        ├── 9_analises_avancadas/             # primeira tabela de MDR (a que relata 0% de MDR)
        └── 10_visualizacao_resultados/       # 4 das 6 figuras que o notebook salva
```

**Gravado pelo notebook no Google Drive e nunca versionado:** as métricas de montagem dos 774 arquivos
(`métricas_fundamentais.csv`), a tabela de padronização da fonte, o conjunto de 75 sequências usado como
consulta no BLAST (`card_salmonella_genes.fasta`), a matriz de presença/ausência, as tabelas de prevalência
por sequência e por classe de droga, a segunda tabela de MDR (`classificacao_mdr_corrigida.csv`), as
coordenadas da PCA e duas figuras (o heatmap por fonte e a rede de coocorrência).

**Lido pelo notebook e ausente do repositório:** a exportação de isolados (`NCBI dataset isolates.csv`), o
`nucleotide_fasta_protein_homolog_model.fasta` do CARD, as duas tabelas derivadas do CARD por uma célula hoje
desativada (`referencia_card_salmonella.csv`, `referencia_card_completa.csv`) e 385 das 774 montagens: 354
das 716 da coorte e 31 das 58 que reprovaram nos critérios de qualidade. Veja
[Como reproduzir](#como-reproduzir).

---

## Dados

| Fonte | O que foi obtido | O que o notebook faz com isso |
|---|---|---|
| [NCBI Pathogen Detection](https://www.ncbi.nlm.nih.gov/pathogens/) | exportação do Isolates Browser: 4.783 registros, *S. enterica*, Brasil, 17 colunas | cruzada com as montagens pelo acesso. O código usa seis colunas: `Assembly`, `#Organism group`, `Location`, `Create date`, `Isolation source`, `BioSample`. As outras onze, entre elas `Serovar`, `Computed types` e `AMR genotypes`, são levadas para as tabelas de saída e nunca são usadas: o notebook só imprime o tipo de cada uma e quantos valores faltam |
| [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) | 774 montagens de genomas (FASTA), baixadas fora do notebook | métricas de montagem, e a sequência contra a qual cada busca BLAST é feita. O notebook não tem etapa de download nem lista de acessos: processa os FASTA que estiverem na pasta |
| [CARD](https://card.mcmaster.ca/) | `nucleotide_fasta_protein_homolog_model.fasta` e `aro_index.tsv` | 75 sequências usadas como consulta no BLAST, e a classe de droga de cada uma |

Dois elementos do repositório ajudam a datar o download dos dados. Os oito arquivos de genes individuais do
CARD, da primeira abordagem, trazem a data de 06/11/2026, e a submissão mais recente no `data_summary.tsv` é
de 06/11/2026, de modo que essa tabela foi obtida nesse dia ou depois. Quando foram baixados a exportação de
isolados, as 774 montagens e os arquivos do CARD que a análise usa não está registrado, e a versão do CARD
também não.

A coluna `AMR genotypes` da exportação traz o genótipo de resistência que o NCBI publica para um isolado; ela
está vazia em 240 dos 4.783 registros da exportação e em 41 dos 716 genomas da coorte. As notas de método do
próprio notebook mencionam que os dados do NCBI vêm "com genes AMR já anotados em muitos casos", mas nenhuma
célula usa o conteúdo dessa coluna. Ela só é usada na revisão descrita em
[Problemas conhecidos](#problemas-conhecidos-revisão-de-dezembro-de-2026).

---

## Método, como foi implementado

```
 exportação de isolados (4.783)      774 arquivos FASTA de montagem      CARD, protein homolog model
 seis das 17 colunas são usadas      (já no Drive)                       FASTA de nucleotídeos
              │                              │                                 │
              │                 métricas calculadas de cada FASTA     mantém os registros cujo acesso ARO
              │                 (contigs, tamanho, N50, GC, Ns)       está na tabela de referência "Salmonella"
              │                              │                                 │
              └───── cruzamento pelo acesso ─┤                         75 sequências de consulta
                                             ▼                                 │
                      critérios de inclusão e de qualidade: 716 genomas        │
                                             │                                 │
                      padronização do táxon e da fonte de isolamento           │
                                             │                                 │
                                             ▼                                 ▼
                    por genoma: makeblastdb e depois blastn com opções padrão (75 consultas vs genoma)
                    mantém linhas com identidade ≥ 95% e tamanho do alinhamento / tamanho da consulta ≥ 90%
                                             │
                                     8.557 linhas mantidas
                                             ▼
                    matriz de presença/ausência: 716 genomas × 43 sequências de referência
                                             │
      ┌──────────────┬────────────────┬──────┴─────────┬──────────────┬─────────────────┐
  prevalência   Kruskal–Wallis    coocorrência     MDR, três       PCA, dois      gráficos por
  por sequência por fonte         de Jaccard       ou mais classes componentes    estado e por ano
```

**Coorte.** Para cada um dos 774 arquivos FASTA o notebook calcula número de contigs, tamanho total, maior
contig, N50, conteúdo GC e número de bases `N`, e cruza o resultado com a exportação de isolados pelo acesso
extraído do nome do arquivo. Todos os 774 têm correspondência. Critérios obrigatórios: `#Organism group`
contém *Salmonella enterica*; `Location` contém *Brazil*; tamanho total entre 3,5 e 6,0 Mb; pelo menos um
contig. Mantém-se uma montagem por BioSample (maior N50, depois menos contigs). Critérios de qualidade: N50 ≥
50 kb; menos de 500 contigs; menos de 1.000 `N`.

774 arquivos → 774 passam nos critérios obrigatórios → 774 após a etapa por BioSample → **716** passam nos
critérios de qualidade. Fonte de isolamento ausente é preenchida com `Desconhecido`, não excluída. `Year` são
os quatro primeiros caracteres de `Create date`.

**Padronização.** O nome do táxon passa por uma tabela de cinco entradas (todos os registros já dizem
*Salmonella enterica*, então nada muda). A fonte de isolamento é mapeada por correspondência exata, através de
uma tabela de 24 entradas, para seis categorias nomeadas, das quais cinco aparecem nesta coorte; o que não
está na tabela vira `Outros/Desconhecido`. Segue-se uma segunda checagem de duplicatas, que não remove nada.

**Conjunto de consulta.** A célula do BLAST lê do Drive uma tabela de referência,
`referencia_card_salmonella.csv`. O código que a monta está em uma célula hoje desativada: ele junta o
`aro_index.tsv` do CARD com os cabeçalhos do FASTA do protein homolog model e marca um registro como
*Salmonella* quando o organismo no cabeçalho FASTA, ou o nome ARO, contém a palavra. A célula do BLAST mantém
então as sequências do FASTA do protein homolog model cuja descrição contém um desses acessos ARO: 75
sequências. Só esse FASTA é lido, e o rastreio registra se uma sequência de referência está presente, sem
identificar mutações, de modo que a resistência por mutação pontual fica fora da busca.

**Rastreio.** Para cada genoma o notebook monta um banco BLAST de nucleotídeos a partir da montagem
(`makeblastdb`) e busca nele as 75 sequências (`blastn` com a consulta, o banco, o arquivo de saída e um
formato tabular de sete colunas; nenhum parâmetro de busca é definido, então todos são os padrões do BLAST+).
Os limiares são aplicados depois, em pandas: a linha é mantida quando a identidade é de pelo menos 95% e o
tamanho do alinhamento dividido pelo tamanho da consulta é de pelo menos 90%. Toda linha que passa é mantida;
não há seleção do melhor hit. Uma sequência de referência com pelo menos uma linha mantida em um genoma é
registrada como presente nele.

**Análises.** Prevalência por sequência de referência; uma prevalência por classe de droga do CARD, na qual o
mapeamento de sequência para classe falha e tudo cai em uma única classe (item 7); teste de Kruskal–Wallis
sobre o número de sequências por genoma entre as fontes padronizadas (grupos com mais de cinco genomas);
similaridade de Jaccard entre as 33 sequências presentes em pelo menos 1% dos genomas, com um heatmap agrupado
e uma rede dos pares com Jaccard ≥ 0,2; um rótulo de multirresistência (MDR) para genomas com três ou mais
classes de droga, calculado duas vezes; PCA da matriz binária padronizada; um heatmap de prevalência por
fonte; contagem média por estado e por ano; um dendrograma de Ward com 100 genomas amostrados ao acaso.

---

## Resultados, como o notebook relata

Os números desta seção são saídas salvas no notebook, arredondadas aqui; as conclusões são paráfrase das
células de texto finais. A seção seguinte explica quais deles não significam o que parecem significar.

| | |
|---|---|
| Genomas rastreados | 716 |
| Linhas de BLASTn que passaram nos filtros (a célula do BLAST imprime "Identificados 8557 genes de resistência"; o texto final as chama de alinhamentos) | 8.557 |
| Sequências de referência com pelo menos uma linha aprovada ("genes distintos") | 43 de 75 |
| Sequências de referência por genoma | média 10,08, mediana 9, de 4 a 24 |
| Kruskal–Wallis entre as seis fontes | H = 115,93, p = 2,28 × 10⁻²³ |
| MDR, primeira classificação | 0,00% |
| MDR, segunda classificação ("corrigida") | 100,00% |
| PCA | PC1 24,73% e PC2 16,20% da variância |

**Sequências de referência mais prevalentes** (o notebook imprime as 15 primeiras): `AAC(6')-Iaa`,
`AAC(6')-Iy` e `sdiA` 100%; `MdtK` 99,2%; `mdsA` e `golS` 93,9%; `mdsB` e `mdsC` 93,6%; `FosA7` 32,0%;
`CMY-23` 26,1%; `aadA21`, `aadA22`, `aadA23` e `aadA24` 12,7% cada; `TEM-103` 9,9%.

![As 20 sequências de referência mais prevalentes](Data/ResistoMap/NCBI%20Salmonella%20Enterica/data_arquivos/10_visualizacao_resultados/prevalencia_barras_genes.png)

**Sequências por genoma, por fonte de isolamento padronizada:**

| Categoria de fonte | Genomas | Média | Mediana |
|---|---|---|---|
| Alimento (Carne/Processados) | 55 | 12,35 | 10 |
| Alimento (Geral) | 15 | 10,40 | 10 |
| Ambiental (Água) | 60 | 8,22 | 8 |
| Animal (Avícola) | 41 | 10,15 | 8 |
| Clínico (Humano/Animal) | 112 | 8,08 | 8 |
| Outros/Desconhecido | 433 | 10,55 | 10 |

**O que o notebook conclui** (nas células de texto finais):

- que a análise de MDR computou zero isolados multirresistentes, o que o próprio texto atribui ao fato de o
  dicionário de classes ter colocado os genes dominantes em uma única categoria;
- que foram encontradas diversas variantes de `blaTEM` (`TEM-1`, `TEM-103`, `TEM-135`) e que o agrupamento
  delas na rede de coocorrência sugere dispersão clonal de plasmídeos específicos, ou dispersão
  epidemiológica compartilhada na avicultura e na clínica veterinária brasileiras;
- que Goiás teve a maior média de genes por genoma, seguido por Minas Gerais, resultado que o texto sugere
  estar ligado à produção de alimentos em Goiás, enquanto as limitações do mesmo notebook dizem que as
  diferenças entre estados refletem sobretudo o esforço de sequenciamento;
- que `golS`, `sdiA` e o sistema `mdsABC` são determinantes intrínsecos conservados no cromossomo;
- que presença de gene não é resistência fenotípica.

Os itens 7, 2 e 10 abaixo tratam das três primeiras.

Quatro das seis figuras que o notebook salva estão no repositório: o gráfico de barras das 20 mais
prevalentes, acima, o dendrograma, a contagem média por estado e a contagem média por ano. As outras duas (o
heatmap por fonte e a rede de coocorrência) só podem ser vistas como saídas embutidas no notebook, assim como
outros sete gráficos que ele exibe e nunca salva.

---

## Problemas conhecidos (revisão de dezembro de 2026)

**Nenhuma das verificações desta seção está no notebook.** É uma revisão do código do notebook e das tabelas
versionadas, feita em dezembro de 2026. Toda contagem que os arquivos versionados permitem é refeita por
[`audit/check_readme_numbers.py`](audit/check_readme_numbers.py), que só precisa da biblioteca padrão do
Python; a saída dele está em [`audit/output.txt`](audit/output.txt). As contagens sobre arquivos que não estão
no repositório (a exportação de isolados, as 774 montagens, o conjunto de 75 sequências de consulta) são
citadas das saídas salvas no notebook ou são somas e diferenças de números impressos nelas, e as afirmações
que o repositório não permite decidir estão marcadas como tal.

Em resumo:

- Cerca de três quartos (77%) das presenças de gene que o notebook conta são de genes cromossômicos
  encontrados em 93,6% a 100% desta coorte.
- Os 43 "genes distintos" são 19 padrões de detecção distintos: alelos de um mesmo gene são contados em
  separado.
- Em comparação com os genótipos de resistência que o NCBI publica para as mesmas montagens, o rastreio
  detecta cerca de um terço dos genes de resistência adquiridos, e a maioria dos nomes de alelo que ele relata
  não corresponde ao alelo presente.
- As duas taxas de MDR são artefatos do código; os dois estados no topo do ranking, Goiás e Minas Gerais, têm
  dois e três genomas, e um dos dois contados como Goiás é de Santa Catarina; e o eixo de ano é o ano em que o
  registro foi criado, não o ano de isolamento.
- A coorte é a parte mais antiga da coleção, não uma amostra dela.

### A. Visível no próprio código e nas tabelas do notebook

**1. Genes cromossômicos são contados como resistência.** Oito das 43 sequências de referência são genes
cromossômicos de *S. enterica*: `AAC(6')-Iaa` e `AAC(6')-Iy` (um único gene cromossômico de acetiltransferase,
detectado sob dois nomes; em condições normais ele é silencioso,
[Magnet *et al.*, 1999](https://doi.org/10.1128/jb.181.21.6650-6655.1999)), `mdsA`, `mdsB`, `mdsC` e o
regulador `golS` (um sistema de efluxo), `MdtK` (um transportador) e `sdiA` (um regulador). Estão em 93,6% a
100% da coorte e respondem por **7,7 das 10,1 sequências por genoma, em média (77%)**. São as oito primeiras
barras da figura acima. Os 44 genomas sem o bloco `mds`/`golS` são todos Typhi ou Paratyphi A na coluna
`Serovar` da exportação. A discussão do notebook chega a chamar cinco deles de intrínsecos (`golS`, `sdiA` e
o sistema `mdsABC`; não menciona os outros três), mas as contagens, a comparação entre grupos, a PCA e a
classificação de MDR incluem os oito. Deixando os oito de lado (daqui em diante, o "bloco cromossômico"),
**336 dos 716 genomas não têm nenhum hit**.

**2. Alelos de um mesmo gene são contados como genes separados.** A célula do BLAST mantém toda sequência de
referência que passa nos limiares, então um genoma com um gene `blaTEM` é pontuado como se carregasse nove.
Nove referências `TEM` batem exatamente nos mesmos 71 genomas; quatro referências `aadA` nos mesmos 91; quatro
referências `CTX-M` nos mesmos 31; três referências `MCR-1` nos mesmos 10; outras cinco referências `CTX-M`
nos mesmos 2. No total, as 43 sequências formam **19** padrões de detecção distintos (em dois deles, o que
aparece junto não são alelos, e sim genes cromossômicos encontrados exatamente nos mesmos genomas: `sdiA` com
o par `AAC(6')`, e `golS` com `mdsA`). Na figura, as quatro barras `aadA` e as seis barras `TEM` de mesmo
comprimento são dois desses grupos. O notebook interpreta o agrupamento das variantes de `TEM` na rede de
coocorrência como indício de dispersão clonal de plasmídeos específicos ou de dispersão epidemiológica
compartilhada; na verdade, o agrupamento resulta desse artefato.

**3. Os 8.557 são linhas de alinhamento, não genes.** Correspondem a 7.216 pares genoma × referência
distintos; o restante são linhas adicionais de um par já contado. O valor de "cobertura" é o tamanho do
alinhamento sobre o tamanho da consulta, e por isso 116 linhas passam de 100%. A tabela não guarda o contig
nem as coordenadas do hit, de modo que os hits não podem ser localizados nem distinguidos.

### B. Comparação com os genótipos que o NCBI publica (fora do notebook)

A exportação de isolados tem uma coluna, `AMR genotypes`, cujo conteúdo nenhuma célula do notebook usa (uma
célula a lista entre as colunas e imprime quantos valores faltam). Ela traz o genótipo de resistência que o
NCBI Pathogen Detection publica para uma montagem, e que o NCBI calcula com uma ferramenta própria, o
AMRFinderPlus
([FTP de patógenos do NCBI, ReadMe](https://ftp.ncbi.nlm.nih.gov/pathogen/ReadMe.txt)).
**O AMRFinderPlus não foi executado neste projeto**; a coluna simplesmente veio com o download. Ela está
preenchida para 675 dos 716 genomas e é usada aqui, a posteriori, como referência externa. É uma segunda
predição computacional, não um padrão-ouro.

**4. A maioria dos nomes de alelo não corresponde ao alelo presente.** O que o NCBI relata para os genomas por
trás de cada rótulo do BLAST:

| Rótulo do BLAST nas tabelas do notebook | Genomas | O que o NCBI relata para os mesmos genomas |
|---|---|---|
| `CMY-23` | 187 | `blaCMY-2` nos 187 |
| `QnrB5` | 52 | `qnrB19` nos 52 |
| `CTX-M-4`, `-5`, `-6`, `-7` | 31 | `blaCTX-M-2` nos 31 |
| `CTX-M-83`, `-84`, `-85`, `-86`, `-90` | 2 | `blaCTX-M-65` nos dois |
| `MCR-1.6`, `-1.19`, `-1.23` | 10 | `mcr-1.1` nos 10 |
| `aadA21`, `-22`, `-23`, `-24` | 91 | `aadA1` em 87 (com `aadA22` em 2 deles), `aadA22` nos outros 4 |
| `AAC(6')-Ib11`, `AAC(6')-Ib-cr8` | 7 | `aac(6')-Ib` ou `aac(6')-Ib'`, não a variante `-cr` |
| nove rótulos `TEM` | 71 | `blaTEM-1` em 66, `blaTEM-135` em 3, `blaTEM-116` em 1, `blaTEM` sem alelo em 1: em 69 dos 71 o nome certo é um dos nove |
| `Sent_cmlA` | 8 | `cmlA1` em 7, `cmlA4` em 1 |
| `dfrA15b` | 1 | `dfrA15` (com `dfrA51`) |
| `FosA7`, `dfrA8`, `dfrA25`, `MCR-9.1` | 229, 12, 3, 1 | o mesmo gene (subvariantes de `fosA7` em 9 dos 229) |

As famílias gênicas estão certas. Os nomes de alelo dos grupos `CMY`, `CTX-M`, `QnrB` e `MCR-1` não estão, e
os do grupo `aadA` estão certos em 6 dos 91 genomas; são esses os nomes em todas as tabelas e figuras que
listam genes. A própria tabela do projeto é coerente com isso: nenhum desses rótulos tem correspondência
perfeita em genoma algum (`CMY-23` fica em 99,91% de identidade nos 187), enquanto `dfrA8`, `dfrA25` e
`MCR-9.1` batem em 100%. Identidade abaixo de 100% não é prova por si só, porém: nenhuma linha de `TEM-1`
chega a 100% (a melhor é 99,88%), em genomas nos quais o NCBI relata `blaTEM-1`.

**5. Cerca de dois terços dos genes de resistência adquiridos não são detectados.** Contando um determinante
por grupo gênico por genoma, aceitando qualquer alelo como acerto (qualquer `aadA` por qualquer `aadA`) e
deixando de fora os genes `mds` e as mutações pontuais, o NCBI lista 2.062 determinantes nos 675 genomas.
Todos eles são contados aqui como adquiridos. O rastreio por BLAST tem hit para **705 deles (34%)**. Ele não
relata nada que o NCBI não relate.

- O número muda pouco quando o agrupamento muda: 34,8% contando só as entradas do NCBI marcadas como
  `COMPLETE`; 33,8% mantendo separados `sul1`/`sul2`/`sul3`, `mcr-1`/`mcr-9` e `fosA3`/`fosA7`. Se o nome
  exato do alelo for exigido, cai para 15% (311 de 2.108), que é o item 4 visto pelo outro lado.
- Esse percentual depende muito de um único gene. 229 dos 705 são `fosA7`, descrito pela primeira vez como
  gene cromossômico do sorovar Heidelberg ([Rehman *et al.*, 2017](https://doi.org/10.1128/AAC.00410-17));
  aqui ele está nos 216 genomas que o sorotipo calculado pelo NCBI atribui a Heidelberg e em apenas outros 13.
  Sem ele, o rastreio detecta 476 de 1.831 (26%).
- O que mais escapa, em número de genomas: os genes `sul` 334, `tet(A)` 296, `dfrA1`, `dfrA12` e outros
  alelos de `dfrA` 82, `aph(3'')-Ib` 79, `aph(6)-Id` 78, `tet(B)` 62, `floR` 37, `aadA` 36 (`aadA2` em 31
  deles), `aph(3')-Ia` 36, `aac(3)-IVa` 33, `aph(4)-Ia` 33. O `blaCTX-M-8`, gene de β-lactamase de espectro
  estendido, está em 13 genomas segundo o NCBI, e 12 deles não têm nenhum hit de `CTX-M`.
- O NCBI relata ainda uma mutação pontual de resistência em 331 dos 675 genomas (327 das 335 entradas são em
  `gyrA`). Uma busca por genes inteiros não enxerga isso.

Os genes `sul`, `tet`, `aph`, `floR` e `aac(3)` dessa lista não têm nenhuma referência entre as 43 sequências
que produziram algum hit; para `dfrA`, `aadA` e `CTX-M`, as referências que produziram hit são outros alelos.
O repositório não permite mostrar se os genes que escapam estavam ausentes das 75 consultas ou presentes e
abaixo dos limiares, porque o arquivo de consulta não foi versionado. A regra de seleção torna a ausência a
explicação provável: uma sequência do CARD só era mantida se a entrada dela no CARD citasse *Salmonella*, e o
organismo em um cabeçalho do CARD é aquele de onde veio a sequência de referência, não uma lista das espécies
em que o gene circula.

**6. Em pelo menos 44 genomas nos quais o rastreio só encontra o bloco cromossômico, o NCBI relata um gene
adquirido.** Dos 336 genomas sem hit fora do bloco cromossômico, o NCBI também não relata gene adquirido em
251 e relata pelo menos um em 44 (mais frequentes: `dfrA`, `sul`, `tet(A)`, `aadA` e `aph(3'')-Ib`). Nos
outros 41 a coluna está vazia. Esses 41 são todos Typhi ou Paratyphi A na coluna `Serovar` e todos sem os
genes `mds`. Em 208 dos 251 genomas, os genes `mds` são a única coisa que o NCBI relata (os outros 43 têm
também uma mutação pontual); a célula vazia, portanto, muito provavelmente significa que nada foi encontrado,
mas o repositório não permite confirmar.

### C. Estatísticas construídas sobre essas contagens

**7. As duas taxas de multirresistência são artefatos.** A primeira classificação procura cada coluna da
matriz em um mapa indexado pelo cabeçalho FASTA completo, enquanto as colunas são identificadores de consulta
do BLAST (o cabeçalho cortado no primeiro espaço). Nada casa, toda sequência cai em `Outros/Desconhecido`,
todo genoma fica com uma classe e o MDR dá 0%. O `classificacao_mdr.csv` versionado é essa tabela, e o mesmo
mapa defeituoso produz o gráfico de barra única da prevalência por classe de droga. A célula seguinte reindexa
o mapa pelo acesso ARO, o que funciona, e então conta toda classe de droga que o CARD lista para todo hit. A
saída dela põe os 716 genomas na classe MDR, de modo que os 336 genomas que só têm o bloco cromossômico
também passam do limiar de três classes, e o MDR dá 100%. As conclusões do notebook citam o 0% e não
mencionam o 100%. Nenhum dos dois deve ser citado. O notebook não cita fonte para o limiar de três classes. A
definição de MDR mais citada, a de
[Magiorakos *et al.* (2012)](https://doi.org/10.1111/j.1469-0691.2011.03570.x), baseia-se em teste de
suscetibilidade e seu escopo exclui *Salmonella*; um número derivado só de genes teria de ser rotulado como
predito, e exige corrigir antes os itens 1, 2 e 5.

**8. A comparação entre fontes tem 60% de não classificados, sobre uma contagem 77% cromossômica.** 433 dos
716 genomas estão em `Outros/Desconhecido`, mais do que as cinco categorias nomeadas somadas: 146 tinham a
fonte de isolamento vazia, e 287 tinham um texto que a tabela de correspondência não contém (12 deles só
indicam dado ausente, como `not provided`; os textos reais mais frequentes são `slaughterhouse` 24, `flock
environment broiler (Gallus gallus)` 20 e `stool` 19). A tabela tem 24 entradas, com correspondência exata,
que diferencia maiúsculas de minúsculas. Dezenove delas são os 19 textos de fonte mais frequentes da
exportação completa de 4.783 registros, como o notebook os lista; só 11 das 24 ocorrem na coorte. O teste de
Kruskal–Wallis roda sobre os seis grupos, com a contagem bruta do item 1 e sem teste post-hoc. O título da
célula também anuncia uma comparação por ano; só a fonte é testada.

### D. Coorte e metadados

**9. A coorte é a parte mais antiga da coleção, não uma amostra dela.** A exportação lista 4.563 registros com
montagem e a tabela do Datasets lista 4.561, mas só 774 arquivos FASTA foram analisados. Os 743 que podem ser
identificados a partir deste repositório (os 716 da coorte e 27 arquivos versionados que reprovaram nos
critérios de qualidade) estão todos nas primeiras 775 linhas do `data_summary.tsv`, que está ordenado por
acesso; os outros 31 não estão nomeados em lugar nenhum. Os acessos são emitidos mais ou menos em ordem de
submissão: tirando duas montagens que receberam nova versão em 2023, todas as montagens desse grupo de 743
foram submetidas até 18 de maio de 2022, e as 3.786 montagens listadas depois da linha 775 foram todas
submetidas nesse dia ou depois. A listagem que o próprio notebook faz da exportação mostra o que isso deixa de
fora: 4.084 dos 4.783 registros (85%) foram criados de 2022 a 2026, contra 89 dos 716 da coorte, e as duas
fontes de isolamento mais frequentes da exportação, `fresh water stream` (991 registros) e `dam water` (896),
correspondem a 13 e 46 genomas da coorte. Como os 774 foram escolhidos não está registrado.

**10. O ranking por estado se apoia em poucos genomas, alguns atribuídos ao estado errado.** 589 dos 716
registros trazem apenas `Brazil` como local. Os outros 127 são texto livre, que o notebook converte em estado
procurando cada chave de um dicionário de dez estados em qualquer posição do texto. 117 recebem um estado, e
8 deles recebem o estado errado, porque as chaves são procuradas como trechos de texto: `Fraiburgo, SC` é
contado como Goiás (`go`), `Curitiba` e `Paraiba` (estado que o dicionário não tem) como Bahia (`ba`),
`Ribeirao Preto` e `Sao Jose do Vale do Rio Preto` como Paraná (`pr`), e `Mato Grosso do Sul` como Mato
Grosso. Nenhum dos três genomas contados como Bahia é da Bahia. A conclusão de que Goiás tem a maior média se
apoia em dois genomas, um dos quais é o registro de Fraiburgo; Minas Gerais, em segundo lugar, tem três.

**11. "Ano" não é o ano de isolamento.** São os quatro primeiros caracteres do campo `Create date` da
exportação, que o próprio rótulo do eixo da figura chama de *Ano de Registro*; a exportação não tem coluna de
data de coleta. A figura temporal mostra a contagem média por genoma em função desse ano, com um título que
traz "2015 - 2026", enquanto a coorte só tem registros de 2015 a 2023, com dois genomas no primeiro ano e dois no
último.

**12. Genótipo não é fenótipo.** Nenhum dado de teste de suscetibilidade é usado. A presença de um gene é uma
afirmação sobre a sequência, não sobre se o isolado seria resistente no laboratório. O próprio notebook diz
isso.

### E. Reprodutibilidade

**13. Não roda a partir de um clone, e o notebook salvo não é uma execução única e limpa.**

- Está preso ao Colab e a um Drive: comandos `drive.mount`, `!pip`, `!apt-get` e `%cd`, todos os caminhos de
  dados sob `/content/drive/MyDrive/Colab Notebooks/ResistoMap/` e uma pasta temporária do BLAST sob
  `/content/`.
- Sete células estão desativadas por um `'''` de abertura que nunca é fechado. Cada uma é um erro de sintaxe
  (a saída salva da primeira mostra isso), então o *Executar tudo* é interrompido ali. Uma delas monta a tabela de
  referência do CARD de que as células de BLAST e de MDR precisam, e a grava em uma pasta diferente da que
  essas células leem.
- Os contadores de execução estão fora de ordem e várias células guardam saída sem contador, de modo que o
  notebook salvo não é o registro de uma execução do início ao fim.
- Faltam os arquivos de entrada listados em [O que há neste repositório](#o-que-há-neste-repositório) e 354
  das 716 montagens da coorte. A célula do BLAST pula, sem nenhuma mensagem, o genoma cujo arquivo está
  ausente, e a etapa da matriz o registra como se não carregasse nada.
- Não existe arquivo de ambiente. As versões só aparecem em saídas salvas de células (os logs de instalação
  e uma impressão de versão): Python 3.13, Biopython 1.88, pandas 2.2.3, numpy 2.4.6 e BLAST+ 2.12.0. As de
  scipy, matplotlib, seaborn, networkx e scikit-learn não estão registradas, e a versão do CARD também não.
- Os códigos de retorno de `makeblastdb` e `blastn` nunca são verificados, e um mesmo arquivo temporário de
  saída é reutilizado para todos os genomas.
- A célula final de "auditoria de reprodutibilidade" verifica se 16 arquivos existem no Drive do autor (10
  tabelas e 6 figuras) e imprime o número de linhas de cada tabela. Não compara nada, então passa desde que
  os arquivos estejam lá. Sete dos 16 não estão neste repositório.

---

## Como reproduzir

**As contagens da revisão** podem ser refeitas a partir de um clone, sem instalar nada:

```
python3 audit/check_readme_numbers.py
```

**O notebook**, como está versionado, só pode ser executado no Drive do autor, e mesmo lá apenas célula a
célula, pulando as sete células desativadas. Para refazer a análise seria preciso:

1. `NCBI dataset isolates.csv`: a exportação do Isolates Browser do NCBI Pathogen Detection, *Salmonella
   enterica*, local Brasil.
2. As 774 montagens em que o notebook foi executado, do NCBI Datasets. As 716 da coorte estão listadas na
   coluna `Arquivo` de `2_inclusão_exclusão/inclusão_exclusão.csv`; 362 delas estão em `Data/`. As 58 que
   reprovaram nos critérios de qualidade não estão listadas em lugar nenhum (27 delas estão entre os arquivos
   versionados).
3. O `aro_index.tsv` e o `nucleotide_fasta_protein_homolog_model.fasta` do CARD, de
   <https://card.mcmaster.ca/download>; depois, reativar a célula desativada que monta a referência, para
   produzir `referencia_card_salmonella.csv` e `referencia_card_completa.csv`, e mover a saída dela para a
   subpasta `Referências CARD/` que as células seguintes leem.
4. BLAST+ (2.12.0 na execução original) e Python 3.13 com Biopython, pandas, numpy, scipy, matplotlib,
   seaborn, networkx e scikit-learn.
5. Remover a célula exclusiva do Colab, apagar as demais células desativadas e trocar todo caminho
   `/content/...` por um caminho local.
6. Ter todos os FASTA da coorte no lugar antes de rodar a célula do BLAST, porque arquivo ausente é pulado em
   silêncio.

O notebook não registra o tempo de execução.

---

## O que a reescrita vai mudar

Este repositório foi descontinuado. A análise está sendo reescrita do zero no
[ResistoMapBr](https://github.com/Nathanamarante/ResistoMapBr), como um pipeline reprodutível construído por
etapas. Em dezembro de 2026, esse trabalho está em andamento, ainda sem código publicado. O desenho planejado
para ele:

- **AMRFinderPlus como ferramenta de identificação dos genes**, com o Reference Gene Catalog e a opção
  `--organism Salmonella`, para que a nomenclatura de alelos, as mutações pontuais e o tratamento dos genes
  intrínsecos venham de uma fonte curada, e não de um limiar de identidade do BLAST. É o método que o README
  original anunciava e que este repositório nunca implementou. Será a única ferramenta de detecção, e as
  chamadas dela serão comparadas com os genótipos que o NCBI publica para os mesmos isolados.
- **Nextflow + contêineres**, com cada ferramenta e cada versão de banco fixadas e registradas no manifesto
  da execução.
- **Uma coorte declarada**: data da exportação, filtros e lista de acessos versionados no repositório, dados
  baixados pelo pipeline em vez de versionados.
- **Testes e integração contínua**, com uma coorte de teste pequena que roda em minutos.
- **Decisões de análise declaradas**: genes adquiridos e mutações pontuais de resistência conhecidas entram nas
  contagens, genes intrínsecos ficam de fora por uma regra com fonte, uma definição explícita e rotulada de MDR
  predito, data de coleta em vez de data de criação, e estado preenchido só quando o registro o informa.

---

## Disciplina, autoria e créditos

Projeto final de **Ambientes de Computação**, disciplina de pós-graduação do Programa de Bioinformática da
Universidade Federal de Minas Gerais (UFMG), cursada como aluno não regular em setembro e outubro de 2026.

O notebook e os dados foram versionados por **Nathan Bryce Amarante de Sá**
([@Nathanamarante](https://github.com/Nathanamarante)), biomédico e mestrando em Bioinformática na UFMG.

---

## Referências

**Software e dados usados pelo notebook**

- Camacho C. *et al.* (2009) BLAST+: architecture and applications. *BMC Bioinformatics* 10:421.
  <https://doi.org/10.1186/1471-2105-10-421>
- Cock P. J. A. *et al.* (2009) Biopython: freely available Python tools for computational molecular biology
  and bioinformatics. *Bioinformatics* 25:1422–1423. <https://doi.org/10.1093/bioinformatics/btp163>
- Alcock B. P. *et al.* (2023) CARD 2023: expanded curation, support for machine learning, and resistome
  prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research* 51:D690–D699.
  <https://doi.org/10.1093/nar/gkac920>
- NCBI Pathogen Detection. <https://www.ncbi.nlm.nih.gov/pathogens/>

**Citados na revisão; não usados pelo notebook**

- Feldgarden M. *et al.* (2021) AMRFinderPlus and the Reference Gene Catalog facilitate examination of the
  genomic links among antimicrobial resistance, stress response, and virulence. *Scientific Reports* 11:12728.
  <https://doi.org/10.1038/s41598-021-91456-0>. Citado porque é com ele que o NCBI calcula a coluna
  `AMR genotypes`.
- Magiorakos A.-P. *et al.* (2012) Multidrug-resistant, extensively drug-resistant and pandrug-resistant
  bacteria: an international expert proposal for interim standard definitions for acquired resistance.
  *Clinical Microbiology and Infection* 18:268–281. <https://doi.org/10.1111/j.1469-0691.2011.03570.x>
- Magnet S., Courvalin P., Lambert T. (1999) Activation of the cryptic *aac(6')-Iy* aminoglycoside resistance
  gene of *Salmonella* by a chromosomal deletion generating a transcriptional fusion. *Journal of
  Bacteriology* 181:6650–6655. <https://doi.org/10.1128/jb.181.21.6650-6655.1999>
- Rehman M. A. *et al.* (2017) First detection of a fosfomycin resistance gene, *fosA7*, in *Salmonella
  enterica* serovar Heidelberg isolated from broiler chickens. *Antimicrobial Agents and Chemotherapy*
  61:e00410-17. <https://doi.org/10.1128/AAC.00410-17>

---

## Licença e termos dos dados

Nenhum arquivo de licença foi adicionado ainda, então vale o direito autoral padrão: o código pode ser lido,
mas não reutilizado.

Os dados redistribuídos aqui não são do autor: as montagens e os metadados de isolados vêm do NCBI, e as
sequências de referência e a tabela de metadados derivada vêm do CARD, que distribui seus dados sob
[termos próprios](https://card.mcmaster.ca/about). Ambos estão citados acima.
