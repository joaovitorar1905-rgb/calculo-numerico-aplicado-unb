# PPC 02 — Método de Bairstow

## Resumo operacional
O programa implementa o método de Bairstow para determinar raízes de polinômios por fatoração iterativa em fatores quadráticos. O código original da pasta da disciplina foi preservado em `main.py`.

## Fundamentação matemática
Busca-se fatorar o polinômio por um fator da forma \(x^2-rx-s\). A cada iteração, a divisão sintética fornece resíduos e coeficientes auxiliares usados para corrigir os parâmetros \(r\) e \(s\). Quando há convergência, as raízes do fator quadrático são calculadas e o grau do polinômio é reduzido.

## Dicionário de variáveis
- `coef` / `a`: coeficientes do polinômio em ordem decrescente.
- `r`, `s`: parâmetros do fator quadrático.
- `b`, `c`: vetores auxiliares da divisão sintética e das correções.
- `tol`: tolerância de convergência.
- `max_it`: limite de iterações.
- `raizes`: raízes calculadas.
- `total_it`: contador de iterações.

## Dependências
- Python 3.10 ou superior.
- Biblioteca padrão `cmath`.
- Matplotlib é importada no código original; confirmar se todos os trechos de plotagem permanecem necessários.

## Entradas e saídas
- Entradas: lista de coeficientes e estimativas iniciais `r` e `s`, definidos no script.
- Saídas: raízes calculadas, quantidade de iterações e, conforme a execução integral do script, gráficos.

## Execução
```bash
python PPC_02_Bairstow/main.py
```

## Validação metodológica
O próprio programa contém um polinômio de teste com raízes conhecidas e experimentos com estimativas iniciais. Documentar a comparação entre raízes exatas e calculadas, os resíduos \(|P(x_i)|\), tolerância e comportamento para diferentes estimativas iniciais. As figuras em `artefatos/` são materiais de apoio; verificar sua correspondência com a versão final do código.

## Referências específicas
- GONTIJO, Rafael Gabler. *Cálculo Numérico Aplicado: Atividade e Programa para casa #2*. Universidade de Brasília, 2026.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. McGraw-Hill.
