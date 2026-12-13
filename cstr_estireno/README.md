# CSTR de estireno

Este segundo reator estuda como a polimerização térmica de estireno pode sair do regime nominal. O modelo é independente do [reator flexível](../reator_flex/). Tem dois estados, a conversão no tanque e a temperatura, e utiliza uma cinética própria.

![Comparação da temperatura, da conversão e da potência térmica nos três cenários](painel.png)

## Como comparar os cenários

Na raiz do repositório, com NumPy, SciPy e Matplotlib instalados, execute um dos comandos.

```sh
python -m cstr_estireno
python -m cstr_estireno --t0 422.5
python -m cstr_estireno --sem-grafico
```

O argumento `--t0` altera somente a temperatura inicial da segunda curva, em kelvin. As demais ficam fixas para comparação. As três partem de 40% de conversão. Uma perturbação de temperatura no inventário do tanque difere de uma mudança na temperatura da corrente de entrada.

| Cenário padrão | Resultado do modelo | Interpretação |
|---|---|---|
| Referência exata, 423 K | Mantém 40% por 90 min | Os dois balanços fecham. A instabilidade só aparece ao testar perturbações. |
| Perturbação inicial de −1 K | Chega a 30% em 49,47 min, a 387,49 K | O tanque perde o regime produtivo escolhido. Ainda há reação. |
| Perda de resfriamento a partir do regime nominal | Atinge 433 K em 10,50 min, com 41,45% de conversão | A geração supera a retirada de calor e a trajetória sai da faixa estudada. |

A linha azul representa o equilíbrio matemático exato. Para este modelo sem controlador, a maior parte real dos autovalores da Jacobiana no ponto nominal é aproximadamente +0,001535 s⁻¹, indicando instabilidade local. Uma curva plana, sozinha, não demonstra estabilidade. Essa conclusão diz respeito ao modelo reduzido em malha aberta.

Os critérios de interrupção são **didáticos**. O programa encerra a integração no primeiro evento entre 433 K, 30% de conversão em queda, 373 K ou 45% de conversão em alta. A duração máxima padrão é de 90 minutos. Interromper o cálculo não desliga fisicamente o reator. As fronteiras não são valores certificados para uma instalação industrial. Não há cálculo de pressão, ebulição, quebra de equipamento ou explosão.

## O que aconteceu em Wingles

Em 14 de julho de 2010, uma queda de energia em uma unidade de poliestireno em Wingles, França, interrompeu a agitação e o resfriamento. Uma linha contínua sofreu fuga térmica. Houve liberação de material e parada da instalação. O relato oficial documenta a ruptura de um disco de alívio. Não há indicação de explosão do vaso nesse relato.

| Hora local | Registro histórico |
|---|---|
| 22h46 | Interrupção da alimentação elétrica principal |
| 23h05 | Aumento de pressão observado em um reator de polimerização |
| 23h18 | Início da recuperação gradual de energia |
| 23h20 | Ruptura do disco e descarga de material |

Fonte primária — [Ministério francês do Desenvolvimento Sustentável, BARPI, ARIA 38617](https://www.aria.developpement-durable.gouv.fr/wp-content/files_mf/A38617_ips38617_003.pdf).

O relatório descreve produção contínua, mas não fornece dados suficientes para reconstruir a cinética, a mistura ou o histórico térmico do equipamento. As curvas partem de outro projeto publicado. **Os tempos da simulação não são os tempos do acidente.** A hipótese de mistura perfeita deixa de ser confiável se a agitação também falhar. A comparação isola somente a perda de troca térmica, mantendo a vazão e a mistura.

## Modelo e referência de cálculo

A base é o estudo [CS-101, *Styrene Polymerization*, de Howard F. Rase](https://coecs.ou.edu/Richard.G.Mallinson/gradkinetics/pdf/Case%20Study%20101.pdf), em *Chemical Reactor Design for Process Plants*, vol. 2, pp. 5–11. As equações CS-1.3 e CS-1.4 usam a hipótese de estado quase estacionário para os radicais. A iniciação térmica de ordem três e a propagação proporcional à concentração de monômero resultam no expoente 5/2 da equação CS-1.11. A dependência de A com temperatura e conversão segue a tabela CS-1.1.

Tomamos a massa específica e a capacidade térmica constantes no ponto de projeto. A concentração equivalente de unidades de monômero livres e incorporadas é M₀. Com inventário total N = V M₀ e alimentação de monômero F em mol/s, a concentração de monômero livre é M = M₀(1 − X). O acúmulo de monômero livre é a diferença entre alimentação e saída, menos o consumo por propagação.

```text
r = A(X,T) M^(5/2)                                [mol/(L s)]
−N dX/dt = F − F(1 − X) − V r                     [mol/s]
dX/dt = (V r − F X) / N                           [1/s]

N Cp dT/dt = (−ΔH) V r − F Cp (T − Tin) − UA (T − Tj)   [W]
```

O calor específico molar Cp é por mol de unidades de monômero. A potência das correntes inclui a saída perfeitamente misturada. Ao desligar a troca com a camisa no modelo, a contribuição das correntes permanece.

| Dado | Valor usado |
|---|---:|
| Temperaturas nominais do tanque, da alimentação e da camisa | 423, 303 e 318 K |
| Vazão molar de entrada | 641/104 mol/s |
| Concentração de monômero no ponto de referência | 4,9506 mol/L |
| M₀ | 4,9506/0,60 mol/L |
| Calor específico mássico | 0,451 cal/(g K) |
| Entalpia de polimerização | −17.500 cal/mol |

Usamos as temperaturas inteiras em K compatíveis com o cálculo publicado, sem converter novamente os valores arredondados. Os balanços estacionários fornecem V = F X/r e UA = F [(−ΔH) X − Cp (T − Tin)]/(T − Tj). O resultado é 2.752,66 L e 80,508 cal/(s K), ou 336,84 W/K. Rase apresenta 2.752,7 L e 80,5 cal/(s K). Os parâmetros são de dimensionamento. Não foram extraídos da fábrica de Wingles.

O modelo mantém UA fixo no cenário nominal e desconsidera retração variável, gradientes locais, variação de viscosidade na troca térmica, dinâmica da camisa, controle, reações secundárias e mudanças de fase. Não serve para dimensionar proteção ou definir limites reais de operação.

## Verificações

Os [testes do segundo CSTR](../tests/test_styrene.py) reproduzem o dimensionamento publicado e comparam a Jacobiana com diferenças finitas. Conferem a trajetória de queda da conversão com um segundo método de integração (Radau) e, sem camisa, verificam a solução exata para a combinação de entalpia `Z = T − (−ΔH) X / Cp`.

```text
Z(t) = Tin + [Z(0) − Tin] exp(−F t / N)
```
