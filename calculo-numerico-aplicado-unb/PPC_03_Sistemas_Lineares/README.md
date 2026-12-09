# PPC 03 — Sistemas lineares e condução transiente

## Resumo operacional
O script modela a condução transiente unidimensional em uma parede plana por diferenças finitas implícitas. O sistema tridiagonal de cada passo temporal é resolvido pelo algoritmo de Thomas implementado no próprio código. A implementação também compara resultados com uma solução analítica em série e considera um caso com geração interna de calor.

## Fundamentação matemática
A discretização espacial e temporal da equação de condução gera, a cada passo, um sistema linear tridiagonal. O algoritmo de Thomas realiza eliminação progressiva e substituição regressiva explorando essa estrutura, sem recorrer a um resolvedor pronto de sistemas lineares. O código contém as equações discretizadas e as condições de contorno aplicadas.

## Dicionário de variáveis
- `k`: condutividade térmica [W/(m K)].
- `rho`: massa específica [kg/m³].
- `cp`: calor específico [J/(kg K)].
- `h`: coeficiente convectivo [W/(m² K)].
- `L`: comprimento característico [m].
- `Ti`, `T_inf`: temperaturas inicial e do fluido [°C].
- `q_geracao`: geração volumétrica de calor [W/m³].
- `numero_nos`, `dx`: discretização espacial.
- `alpha`: difusividade térmica [m²/s].
- `dt`, `numero_passos`: discretização temporal.
- `a`, `b`, `c`, `d`: diagonais e vetor independente do sistema tridiagonal.
- `T_atual`: perfil de temperatura no instante atual.

## Dependências
- Python 3.10 ou superior.
- NumPy para vetores e operações numéricas.
- Matplotlib para gráficos.
- Não utiliza SciPy, conforme indicado nos comentários do código.

## Entradas e saídas
- Entradas: propriedades físicas, dimensões, condições iniciais/de contorno e parâmetros numéricos definidos no início do script.
- Saídas: perfis de temperatura, comparação com solução analítica e gráficos exibidos pelo programa.

## Execução
```bash
python PPC_03_Sistemas_Lineares/main.py
```

## Validação metodológica
O código prevê comparação com solução analítica em série. Documentar erro entre as soluções, influência de `dx` e `dt`, conservação/consistência física e resultados do caso com geração interna. Não substituir o algoritmo de Thomas por um resolvedor pronto.

## Referências específicas
- GONTIJO, Rafael Gabler. *Cálculo Numérico Aplicado: Atividade e Programa para casa #3*. Universidade de Brasília, 2026.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. McGraw-Hill.
