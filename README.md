# Cálculo Numérico Aplicado — UnB

Repositório da disciplina **Cálculo Numérico Aplicado** do Departamento de Engenharia Mecânica da Universidade de Brasília (UnB).

## Descrição

Este repositório reúne implementações computacionais, materiais de estudo e referências desenvolvidos no contexto da disciplina Cálculo Numérico Aplicado (2026/1). O objetivo é documentar os métodos numéricos, explicitar as hipóteses matemáticas e físicas, permitir a reprodução dos resultados e manter um histórico público e auditável das versões dos programas.

## Organização

### Raiz do repositório

| Diretório | Conteúdo |
| --- | --- |
| [`CN j/`](https://github.com/joaovitorar1905-rgb/calculo-numerico-aplicado-unb/tree/main/CN%20j) | **Upload mais recente**: códigos Python da prova (sala, prova1, PPC3, etc.), arquivos de atividades (PDFs de PPC/APC, bisseção, Gauss-Seidel, Newton, etc.), banco de códigos e exercícios práticos |
| [`calculo-numerico-aplicado-unb/`](https://github.com/joaovitorar1905-rgb/calculo-numerico-aplicado-unb/tree/main/calculo-numerico-aplicado-unb) | **Estrutura principal da disciplina** — PPCs e materiais organizados |

### Dentro de `calculo-numerico-aplicado-unb/`

| Diretório | Conteúdo |
| --- | --- |
| `PPC_01_Sedimentacao/` | PPC 1 — sedimentação e integração temporal por RK4 |
| `PPC_02_Bairstow/` | PPC 2 — método de Bairstow para raízes de polinômios |
| `PPC_03_Sistemas_Lineares/` | PPC 3 — condução transiente, diferenças finitas e algoritmo de Thomas |
| `PPC_04_Otimizacao/` | PPC 4 — programa de otimização |
| `Material_de_Estudo/` | Banco de códigos e enunciados complementares usados para estudo |
| `Referencias_Gerais/` | Plano de Ensino e Manual de Boas Práticas |

Cada diretório PPC possui um README interno com resumo operacional, fundamentação, dicionário de variáveis, dependências, entradas/saídas, execução, validação e referências específicas.

## Conteúdo do `CN j/` (upload mais recente)

A pasta raiz `CN j/` contém:

- **Códigos de prática em sala**: `sala1.py`, `sala2.py`, `sala3.py`, `sala4.py`, `sala5.py`, `sala7.py`
- **Códigos de prova**: `prova1.py`, `PPC3.py`
- **Códigos base**: `codigo_base_prova_calculo_numerico.py`, `print('hello word').py`
- **Trabalhos da prova**: `ppc surpresa.py`
- **Resultado**: `resultado7.txt`

A subpasta `CN j/atividades prova/` contém:

- **Enunciados (PDFs)**:
  - `PPC1 e APC1.pdf`
  - `PPC2 e APC2.pdf`
  - `atividade_bissecao_falsa_posicao.pdf`
  - `atividade_eliminacao_gaussiana_barras.pdf`
  - `atividade_eliminacao_gaussiana_reatores.pdf`
  - `atividade_gauss_seidel_placa_2d.pdf`
  - `atividade_inversao_LU_flexibilidade.pdf`
  - `atividade_muller_canal_critico.pdf`
  - `atividade_newton_secante.pdf`
  - `atividade_newton_sistemas_tubulacoes.pdf`
- **Banco de códigos**: `banco_codigos_calculo_numerico.zip` (contém também subpasta `banco_codigos_calculo_numerico/banco_codigos_calculo_numerico/`)

## Instalação

Recomenda-se Python 3.10 ou superior. Em um ambiente virtual:

```bash
python -m venv .venv

# Windows:
.venv\Scripts\activate

# Linux/macOS:
source .venv/bin/activate

python -m pip install -r requirements.txt
```

## Boas práticas adotadas

- Um diretório isolado para cada PPC.
- Código-fonte e README específico dentro de cada prática.
- Enunciados, dados, figuras e artefatos mantidos junto à prática correspondente.
- Nomes de arquivos e variáveis descritivos sempre que possível.
- Dependências declaradas e instruções explícitas de execução.
- Validação numérica documentada, sem alegar precisão não demonstrada.
- Histórico de versões via Git.

## Notas

- A pasta raiz `CN j/` foi adicionada via upload recente e contém códigos de prova, atividades e exercícios práticos não integrados ainda à estrutura principal de PPCs.
- A estrutura principal permanece intacta dentro de `calculo-numerico-aplicado-unb/`.
