# Cálculo Numérico Aplicado — Universidade de Brasília

**Instituição:** Universidade de Brasília (UnB)  
**Unidade:** Faculdade de Tecnologia — Departamento de Engenharia Mecânica  
**Disciplina:** Cálculo Numérico Aplicado  
**Semestre:** 2026/1  
**Discente:** [PREENCHER NOME COMPLETO]  
**Linguagem principal:** Python

## Apresentação
Este repositório reúne implementações computacionais desenvolvidas no contexto da disciplina Cálculo Numérico Aplicado. O objetivo é documentar os métodos numéricos, explicitar as hipóteses matemáticas e físicas, permitir a reprodução dos resultados e manter um histórico público e auditável das versões dos programas.

As implementações devem privilegiar a compreensão dos algoritmos. Conforme o Manual de Boas Práticas, bibliotecas externas ficam restritas a operações matemáticas básicas e visualização; não devem substituir o método numérico que a atividade solicita implementar.

## Organização
| Diretório | Conteúdo |
|---|---|
| `PPC_01_Sedimentacao/` | PPC 1 — sedimentação e integração temporal por RK4 |
| `PPC_02_Bairstow/` | PPC 2 — método de Bairstow para raízes de polinômios |
| `PPC_03_Sistemas_Lineares/` | PPC 3 — condução transiente, diferenças finitas e algoritmo de Thomas |
| `PPC_04_Otimizacao/` | PPC 4 — programa de otimização |
| `Material_de_Estudo/` | Banco de códigos e enunciados complementares usados para estudo |
| `Referencias_Gerais/` | Plano de Ensino e Manual de Boas Práticas |
| `requirements.txt` | Dependências Python |
| `.gitignore` | Arquivos temporários ignorados pelo Git |

Cada diretório PPC possui um README interno com resumo operacional, fundamentação, dicionário de variáveis, dependências, entradas/saídas, execução, validação e referências específicas. Os itens ainda não confirmados estão explicitamente marcados como pendentes, para evitar documentar hipóteses como se fossem fatos.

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

## Execução
Execute cada programa a partir da raiz, conforme o comando indicado no README interno do respectivo PPC.

## Boas práticas adotadas
- Um diretório isolado para cada PPC.
- Código-fonte e README específico dentro de cada prática.
- Enunciados, dados, figuras e artefatos mantidos junto à prática correspondente.
- Nomes de arquivos e variáveis descritivos sempre que possível.
- Dependências declaradas e instruções explícitas de execução.
- Validação numérica documentada, sem alegar precisão não demonstrada.
- Histórico de versões via Git.

## Pendências antes da avaliação
1. Substituir o campo do discente pelo nome completo.
2. Revisar cada `main.py` e confirmar que corresponde à versão final submetida no Aprender3.
3. Completar os dicionários de variáveis e as validações metodológicas marcadas como pendentes.
4. Confirmar os imports e dependências efetivamente usados por cada script.
5. Executar todos os programas em ambiente limpo e registrar resultados/figuras reproduzíveis.
6. Conferir se o repositório remoto está público, conforme exigência do Manual.

## Bibliografia geral
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. McGraw-Hill.
- GONTIJO, Rafael Gabler. *Plano de Ensino — Cálculo Numérico Aplicado*. Universidade de Brasília, 2026.
- UNIVERSIDADE DE BRASÍLIA. *Manual de Boas Práticas — Cálculo Numérico Aplicado*. Departamento de Engenharia Mecânica, 2026.
