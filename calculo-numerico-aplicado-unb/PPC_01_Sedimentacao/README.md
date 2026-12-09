# PPC 01 — Sedimentação de uma esfera e integração temporal

## Resumo operacional
Implementação do método de Runge–Kutta de quarta ordem (RK4) aplicado ao problema de sedimentação de uma esfera descrito no material da PPC 1. O script disponibilizado no banco de códigos da disciplina é mantido como ponto de partida; confira as hipóteses, parâmetros e saídas com o enunciado antes da entrega.

## Fundamentação matemática
O problema é formulado como uma equação diferencial ordinária para a velocidade da partícula. O método RK4 aproxima a evolução temporal a partir de quatro avaliações da função de derivada em cada passo:
\[
k_1=f(t_n,y_n),\quad k_2=f(t_n+h/2,y_n+hk_1/2),
\]
\[
k_3=f(t_n+h/2,y_n+hk_2/2),\quad k_4=f(t_n+h,y_n+hk_3),
\]
\[
y_{n+1}=y_n+\frac{h}{6}(k_1+2k_2+2k_3+k_4).
\]
A equação específica, as variáveis adimensionais e os parâmetros devem ser descritos de acordo com a versão final do código e do enunciado.

## Dicionário de variáveis
Consulte os nomes efetivamente empregados em `main.py`. As variáveis principais representam o estado temporal, o passo de integração, os parâmetros físicos/adimensionais e os incrementos RK4 (`k1` a `k4`). Unidades e significado físico devem ser confirmados no enunciado ao atualizar o código.

## Dependências
- Python 3.10 ou superior.
- NumPy e Matplotlib, caso importados pela versão do script.

## Entradas e saídas
- Entradas: parâmetros e condições iniciais definidos no próprio script.
- Saídas: resultados numéricos e/ou gráficos apresentados pelo programa.

## Execução
Na raiz do repositório:
```bash
python PPC_01_Sedimentacao/main.py
```

## Validação metodológica
Ainda precisa ser documentada pelo discente: comparar o resultado numérico com a solução analítica apresentada no enunciado para o caso de Stokes e realizar estudo de refinamento do passo temporal. Registrar erro absoluto/relativo e critérios utilizados.

## Referências específicas
- GONTIJO, Rafael Gabler. *Cálculo Numérico Aplicado: Atividade e Programa para casa #1*. Universidade de Brasília, 2026. Arquivo em `referencias/`.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. McGraw-Hill.
