# Projetos da Faculdade

Este repositorio reúne vários scripts dos códigos cujo vim montando ao longo de minha jornada como estudante universitário. Há outras coisas em outros repo também!
Começou com reatores que montei e umas coisas de ML a parte (quem sabe no futuro os dois..)

## Requisitos

- Python 3.10 ou superior
- NumPy
- SciPy
- Matplotlib
- Pandas
- Scikit

Instalação das dependencias:

```bash
pip install numpy matplotlib pandas scipy scikit-learn
```

## Como executar

Na raiz deste repositório, escolha um dos dois modelos independentes.

| Estudo | Comando | O que observar |
|---|---|---|
| [Reator flexível](reator_flex/) | `python -m reator_flex.main` | Ajuste de temperatura, estabilidade e desempenho da rede A + B ⇌ C → I → P |
| [Polimerização de estireno](cstr_estireno/) | `python -m cstr_estireno` | Perda de produção e excursão térmica em um segundo CSTR |

Ambos aceitam `--sem-grafico` e `--help`. Para testar os modelos, rode `python -m unittest discover -s tests -v`.

Os demais scripts independentes podem ser executados diretamente.
Use algo como Google Colab ou Visual Studio Code para facilitar a sua vida!

Os scripts imprimem resultados numéricos no terminal e, em geral, exibem gráficos com Matplotlib.
