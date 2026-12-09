# Cálculo Numérico Aplicado — UnB

Repositório da disciplina **Cálculo Numérico Aplicado** do Departamento de Engenharia Mecânica da Universidade de Brasília (UnB).

## Descrição

Este repositório reúne implementações computacionais, materiais de estudo e referências desenvolvidas no contexto da disciplina Cálculo Numérico Aplicado (2026/1). O objetivo é documentar os métodos numéricos, explicitar as hipóteses matemáticas e físicas, permitir a reprodução dos resultados e manter um histórico público e auditável das versões dos programas.

## Organização

| Diretório | Conteúdo |
| --- | --- |
| `calculo-numerico-aplicado-unb/PPC_01_Sedimentacao/` | PPC 1 — sedimentação e integração temporal por RK4 |
| `calculo-numerico-aplicado-unb/PPC_02_Bairstow/` | PPC 2 — método de Bairstow para raízes de polinômios |
| `calculo-numerico-aplicado-unb/PPC_03_Sistemas_Lineares/` | PPC 3 — condução transiente, diferenças finitas e algoritmo de Thomas |
| `calculo-numerico-aplicado-unb/PPC_04_Otimizacao/` | PPC 4 — programa de otimização |
| `calculo-numerico-aplicado-unb/Material_de_Estudo/` | Banco de códigos e enunciados complementares usados para estudo |
| `calculo-numerico-aplicado-unb/Referencias_Gerais/` | Plano de Ensino e Manual de Boas Práticas |

Cada diretório PPC possui um README interno com resumo operacional, fundamentação, dicionário de variáveis, dependências, entradas/saídas, execução, validação e referências específicas.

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
