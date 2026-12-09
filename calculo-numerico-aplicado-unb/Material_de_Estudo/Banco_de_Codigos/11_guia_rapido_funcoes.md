# Banco de códigos — Cálculo Numérico Aplicado

## Como usar na prova
1. Abra o arquivo `.py` correspondente ao método pedido.
2. Leia o bloco inicial de comentários: ele resume o problema, o modelo e as funções.
3. Troque apenas os parâmetros e a função matemática conforme o enunciado.
4. Execute com Python 3. Para os arquivos com NumPy/Matplotlib, instale com `python -m pip install numpy matplotlib`.
5. Confira sempre o resíduo, isto é, substitua a solução encontrada nas equações originais.

## Índice
1. `01_bissecao_falsa_posicao.py` — raízes por métodos intervalares.
2. `02_newton_secante_temperatura.py` — raiz de uma função escalar.
3. `03_newton_sistema_tubulacoes.py` — Newton para sistema não linear.
4. `04_gaussiana_reatores.py` — eliminação gaussiana sem pivoteamento.
5. `05_gaussiana_pivoteamento_barras.py` — eliminação com pivoteamento parcial e condicionamento.
6. `06_gauss_seidel_placa.py` — sistema iterativo de temperaturas.
7. `07_inversa_LU_flexibilidade.py` — matriz inversa por resolução de sistemas lineares.
8. `08_muller_canal_critico.py` — Müller, tabela CSV e gráfico.
9. `09_RK4_sedimentacao_PPC1.py` — integração de EDO por Runge–Kutta 4.
10. `10_Bairstow_PPC2.py` — raízes de polinômios por Bairstow.

## Funções e construções Python mais usadas
- `def nome(...):` define uma função reutilizável.
- `return valor` devolve o resultado da função.
- `for k in range(...):` repete um bloco um número conhecido de vezes.
- `if / elif / else` seleciona o que fazer conforme uma condição.
- `abs(x)` valor absoluto; útil para erro e pivôs pequenos.
- `max(a,b)` retorna o maior valor; usado para erro máximo.
- `len(lista)` número de elementos.
- `print(...)` mostra resultados no terminal.
- `raise ValueError(...)` interrompe com mensagem quando os dados não são válidos.
- `try/except` pode capturar erros, se necessário.
- `numpy.array(...)` cria vetor/matriz numérica.
- `numpy.zeros(n)` cria vetor de zeros; `numpy.full(shape,valor)` inicializa matriz.
- `numpy.linalg.solve(A,b)` resolve sistema linear `A*x=b`.
- `numpy.linalg.norm(x, ord=inf)` calcula norma infinita.
- `numpy.linalg.cond(A)` estima condicionamento.
- `numpy.argmax(numpy.abs(v))` índice do maior módulo.
- `numpy.eye(n)` matriz identidade.
- `numpy.allclose(A,B)` verifica igualdade aproximada.
- `math.sin`, `math.cos`, `math.radians` calculam trigonometria, convertendo graus para radianos.
- `cmath.sqrt` permite raiz quadrada complexa.
- `csv.writer` escreve linhas em CSV; `matplotlib.pyplot.plot` cria gráfico.

## Modelos iterativos: lembretes
- **Bisseção:** ponto médio `(a+b)/2`; precisa de mudança de sinal.
- **Falsa posição:** interseção da reta com o eixo x: `(a*f(b)-b*f(a))/(f(b)-f(a))`.
- **Newton:** `x_novo = x - f(x)/f'(x)`; precisa da derivada.
- **Secante:** usa duas aproximações para estimar a derivada.
- **Gaussiana:** elimina abaixo do pivô e depois faz substituição retroativa.
- **Pivoteamento parcial:** troca a linha atual pela que tem maior pivô em módulo.
- **Gauss-Seidel:** atualiza a matriz no próprio lugar; valores novos são usados imediatamente.
- **LU/inversa:** para cada coluna `j`, resolve `K*c_j=e_j`; as colunas formam `C=K^-1`.
- **RK4:** combina quatro estimativas da derivada para avançar uma etapa temporal.
- **Müller:** usa três pontos e uma parábola para calcular a próxima aproximação.
- **Bairstow:** encontra fatores quadráticos sucessivos `x²-rx-s`.

## Importante
Os valores de parâmetros e a forma exata do modelo devem seguir o enunciado entregue pelo professor. O arquivo de sedimentação usa um arrasto simplificado como exemplo de estrutura RK4; substitua pelo modelo de arrasto solicitado na PPC1. O método de Bairstow pode precisar de outras estimativas iniciais; sempre valide as raízes substituindo-as no polinômio original.
