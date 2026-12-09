# PPC 04 — Otimização de potências em uma barra com condução de calor

## Resumo operacional
O programa determina a distribuição de potências térmicas `Q` aplicada em volumes de uma barra para aproximar um perfil de temperatura desejado `Td`, penalizando simultaneamente o esforço de aquecimento. O modelo térmico é discretizado em volumes e gera um sistema linear tridiagonal. O algoritmo de Thomas é implementado manualmente; a otimização utiliza gradiente descendente com passo calculado analiticamente.

## Fundamentação matemática
O modelo discreto é escrito como um sistema linear tridiagonal para a temperatura `T`. A função objetivo combina o erro entre temperatura calculada e desejada com uma penalização quadrática das potências:
\[
J(Q)=\frac{1}{2}\frac{\|T(Q)-T_d\|_2^2}{\Delta T_{ref}^2}
+\frac{\lambda}{2}\frac{\|Q\|_2^2}{Q_{ref}^2}.
\]
O gradiente é calculado com o vetor auxiliar `p`, obtido pela solução de outro sistema tridiagonal. A atualização de `Q` é feita por gradiente descendente com passo `alpha` calculado no código. Os sistemas lineares são resolvidos pelo algoritmo de Thomas implementado no próprio arquivo.

## Dicionário de variáveis
- `L`: comprimento da barra [m].
- `k`: condutividade térmica [W/(m K)].
- `Ac`: área da seção transversal [m²].
- `P`: perímetro [m].
- `h`: coeficiente de convecção [W/(m² K)].
- `T_inf`: temperatura ambiente [°C].
- `N`: número de volumes.
- `dT_ref`: escala de temperatura [K].
- `Q_ref`: escala de potência [W].
- `dx`, `x`: tamanho e centros dos volumes.
- `Td`: perfil de temperatura desejado [°C].
- `G`, `C`: condutâncias térmicas [W/K].
- `sub`, `diag`, `sup`: diagonais da matriz tridiagonal.
- `Q`: vetor de potências aplicadas [W].
- `T`: vetor de temperaturas calculadas [°C].
- `lam`: parâmetro de regularização da função objetivo.
- `J`: função objetivo; `grad`/`g`: gradiente; `alpha`: passo de atualização.

## Dependências
- Python 3.10 ou superior.
- NumPy para vetores, operações matriciais e normas.
- Matplotlib para gráficos.
- Não utiliza um resolvedor externo para o sistema tridiagonal; o algoritmo de Thomas está implementado em `main.py`.

## Entradas e saídas
- Entradas: parâmetros geométricos/térmicos e valores de regularização definidos no início do script (`lambdas = [0.001, 0.02, 0.2]`).
- Saídas: testes de equilíbrio e do gradiente por diferenças finitas, resumo da otimização, distribuição ótima de potências e gráfico `resultados_ppc4.png`.

## Execução
```bash
python PPC_04_Otimizacao/main.py
```
O gráfico é salvo no diretório de trabalho corrente.

## Validação metodológica
O código já inclui (i) teste de equilíbrio para `Q = 0`, verificando se `T = T_inf`; e (ii) comparação do gradiente analítico com diferenças finitas em três componentes. Ao documentar os resultados, registrar os erros observados, a tolerância de convergência `tol`, o número de iterações para cada `lambda` e o comportamento da função objetivo. A comparação por diferenças finitas valida o gradiente, mas não substitui a análise de convergência do processo de otimização.

## Referências específicas
- GONTIJO, Rafael Gabler. *Cálculo Numérico Aplicado: Atividade e Programa para casa #4*. Universidade de Brasília, 2026.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. McGraw-Hill.
