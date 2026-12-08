# Processamento Espectral e Análise Estatística de Dados de Ondas

Repositório dedicado ao desenvolvimento de rotinas em Python para automação de download, controle de qualidade, análise e reconstrução espectral direcional de dados de ondas, utilizando como base histórica as estações oceanográficas do **National Data Buoy Center (NDBC/NOAA)**. A distribuição direcional da energia é reconstruída por três métodos: Fourier truncado, Máxima Entropia (MEM) de Lygre e Krogstad e MEM de Hashimoto e Kobune. O MEM de Hashimoto e Kobune é o método adotado para as análises; Fourier e Lygre e Krogstad ficam como comparação.

O repositório também compara as boias com os espectros direcionais da reanálise **ERA5** (ECMWF) e analisa a distribuição conjunta de $H_s$ e $T_p$ das boias em relação ao conjunto de treinamento sintético do operador neural de Fourier (FNO), incluindo a identificação de registros bimodais.

---

## Boias e anos analisados

| Boia  | Localidade                                     | Anos             |
| ----- | ---------------------------------------------- | ---------------- |
| 41004 | Edisto, Carolina do Sul                        | 2023, 2024, 2025 |
| 41040 | Atlântico Norte, a leste das Pequenas Antilhas | 2019, 2020, 2021 |
| 46080 | Portlock Bank, Golfo do Alasca                 | 2023, 2024, 2025 |

A 46080 apresenta lacunas extensas em 2023 e 2024 (`analise.py` quantifica a perda de registros de cada série).

Na comparação com o ERA5 foi usado um ano de cada boia, de 3 em 3 horas: 2025 para a 41004 e a 46080, e 2019 para a 41040.

---

## Organização das pastas

| Pasta | Conteúdo |
| ----- | -------- |
| `baixa-dados-boias/` | Download e controle de qualidade dos espectros (`download_arquivos.py`), vento e `WVHT` (`wind.py`) e parâmetros integrados (`analise.py`) |
| `histogramas/` | Histogramas de $H_s$ e $T_p$ (`histogramas.py`) e validação do $H_s$ contra o `WVHT` (`valida_hs.py`) |
| `espectro-reconstrucao/` | Reconstrução direcional: espectro sintético (`espectro-teste.py`), instante específico, média diária e média sazonal |
| `valida-reconstrucao/` | Verificação da reconstrução: comparação com a `wavespectra` (`teste_de_espectro_wavespectra.py`) e `valida_reconstrucao.py` |
| `era5/` | Download e decodificação do ERA5 (`era5-baixar-ano.py`, `decodifica_anos.py`) e comparação com as boias: $H_s$ (`compara_hs_ano.py`), espectro direcional (`reconstrucao_espectro.py`) e distribuição conjunta de $H_s$ e $T_p$ (`compara_distribuicao_conjunta_era5.py`) |
| `distribuicao-conjunta/` | Distribuição conjunta de $H_s$ e $T_p$ das boias e cobertura do conjunto sintético (`distribuicao_conjunta_hs_tp.py`), registros bimodais (`bimodalidade_hs_tp.py`, `teste_bimodalidade_sintetico.py`) e mapa das boias (`mapa_boias.py`) |
| `figuras/` | Exemplos das figuras geradas pelos scripts |

---

## Estrutura do Projeto e Scripts

O projeto foi desenvolvido em scripts independentes e especializados para garantir organização, reaproveitamento de dados e facilidade de manutenção:

1. **`baixa-dados-boias/download_arquivos.py`**
   - **Função**: Acessa automaticamente via internet o servidor histórico do NDBC/NOAA. Realiza o download dos arquivos compactados (`.txt.gz`) dos 5 parâmetros essenciais: densidade de energia (`w`), direções de propagação (`alpha1`, `alpha2`) e coeficientes de espalhamento de Fourier (`r1`, `r2`). Arquivos já existentes na pasta local não são baixados novamente.
   - **Controle de Qualidade (QC)**: Nos arquivos históricos, dado ausente é indicado por uma sequência de noves: `999.0` nos arquivos de direção (`alpha1`, `alpha2`) e `999.00` nos de `r1` e `r2`. Esses códigos são substituídos por `NaN`. Em seguida, os coeficientes $r_1$ e $r_2$ válidos têm a escala física corrigida, multiplicando-os por $0.01$ (os arquivos originais armazenam esses valores em centésimos). Nos arquivos de direção, `99` **não** é código de ausência: é uma direção válida (99°). Ao final, consolida tudo em um único dicionário binário compactado (`.pkl`).
   - **Uso como módulo**: Toda a rotina está encapsulada na função `baixar_dados(id_boia, year)`, que retorna o caminho do `.pkl` gerado ou `None` caso algum dos 5 arquivos não exista no servidor. Isso permite que outros scripts baixem automaticamente anos que ainda não estejam disponíveis localmente.

2. **`baixa-dados-boias/wind.py`**
   - **Função**: Realiza o download dos dados meteorológicos padrão da boia (pasta `stdmet` do NDBC, arquivos com sufixo `h`), contendo a direção (`WDIR`) e a velocidade (`WSPD`) do vento local e a altura significativa de onda publicada pelo NDBC (`WVHT`). Se o download não for concluído ou o arquivo não existir, o script informa o problema e encerra.
   - **Controle de Qualidade (QC)**: Substitui os códigos de ausência de medição (`999` para direção, `99.0` para velocidade e `99.0` para `WVHT`) por valores nulos (`NaN`).
   - **Saída**: Cria o índice cronológico `data_registro` e exporta as séries em formato `.csv` (`wind_{boia}_{ano}.csv`), com as colunas `dir` (vento), `vel` (vento) e `height` (`WVHT`). O `wind.py` deve ser executado **antes** do `analise.py`, que usa a coluna `height`, e é também a fonte do vento usado nos scripts de reconstrução direcional.

3. **`baixa-dados-boias/analise.py`**
   - **Função**: Carrega os dados limpos do arquivo `.pkl` e realiza o cálculo dos parâmetros integrados registro a registro para o ano inteiro.
   - **Cálculo de $H_s$**: Obtém a Altura Significativa calculando o momento de ordem zero ($m_0$), que representa a área total sob a curva do espectro de energia ($H_s = 4\sqrt{m_0}$), utilizando a largura de cada faixa de frequência (`np.diff`; a última faixa repete a largura da anterior). O NDBC calcula o `WVHT` também como $4\sqrt{m_0}$, mas com a largura de banda informada para cada sistema de medição (de 0.005 Hz a 0.02 Hz), o que torna a comparação com o `WVHT` uma validação independente.
   - **Cálculo de $T_p$**: Localiza a frequência de pico onde ocorre a maior densidade energética e extrai o Período de Pico através do seu inverso ($T_p = 1/f_p$).
   - **Auditoria Temporal**: Remove registros duplicados e reindexa a série sobre um calendário completo no intervalo de amostragem da boia, expondo os horários sem registro como `NaN` para a contagem de falhas (_gaps_).
   - **Cruzamento com o `WVHT`**: Se existir o `wind_{boia}_{ano}.csv`, cada registro espectral recebe o `WVHT` mais próximo no tempo (`pd.merge_asof`, direção `nearest`, tolerância de 20 minutos), na coluna `height`. Se o arquivo não existir, o script avisa e gera a série sem essa coluna.
   - **Saída**: Cria um índice cronológico unificado (`data_registro`) e exporta as séries temporais consolidadas em formato `.csv` (`series_temporais_{boia}_{ano}.csv`), com `Hs`, `Tp` e `height`.

4. **`histogramas/histogramas.py`**
   - **Função**: Lê as séries temporais em `.csv` de todos os anos de cada boia, concatena e remove duplicatas, e gera as distribuições de frequência estatística das variáveis marinhas para todo o período, sem separar por ano.
   - **Análise Física**: Produz gráficos de barras independentes para identificar o clima de ondas padrão da estação, assimetrias temporais, limites de normalidade e dominâncias dinâmicas de sistemas de vagas (_wind sea_ de períodos curtos) e marulhos (_swell_ de longos períodos). Salvando os outputs automaticamente em imagens `.png` (`histograma_hs_{boia}.png` e `histograma_tp_{boia}.png`). Os títulos indicam a boia, a localidade e o período. O histograma de $H_s$ usa 25 classes. O histograma de $T_p$ tem uma barra por frequência publicada pelo NDBC (47 barras), porque $T_p = 1/f_p$ só assume os valores dessas frequências; as barras seguem a ordem crescente de $T_p$, têm a mesma largura e são rotuladas com o período $1/f_p$ em segundos. As 47 frequências são lidas do cabeçalho do `.pkl`, de modo que frequências sem registros aparecem como barras vazias. Com classes de largura fixa em segundos, cada classe conteria um número diferente de valores possíveis de $T_p$, o que criaria picos e vales artificiais.
   - **Estatísticas de $H_s$**: Marca no histograma a mediana, o valor máximo e o percentil 99 ($P_{99}$, valor de $H_s$ ultrapassado em apenas 1% dos registros), que descreve o mar de tempestade do local de forma mais robusta que o máximo, por não depender de um único evento.
   - **Escala do Eixo Vertical**: Utiliza escala de raiz quadrada no eixo das contagens do histograma de $H_s$, comprimindo as classes com milhares de registros mais do que as classes com poucas dezenas. Isso torna visível a cauda da distribuição (eventos extremos), mantendo no eixo os valores reais de contagem. O eixo vertical do histograma de $H_s$ indica essa transformação ("escala de raiz quadrada") e o do histograma de $T_p$, que é linear, indica "número de registros".
   - **Verificação de Extremos**: A função `checar_vizinhos` localiza o registro de $H_s$ máximo e exibe os registros vizinhos, permitindo verificar se o valor pertence a um evento contínuo (tempestade) ou se é um valor isolado e possivelmente espúrio.
5. **`histogramas/valida_hs.py`**
   - **Função**: Valida o cálculo de $H_s$ do `analise.py` contra o `WVHT` publicado pelo próprio NDBC (coluna `height` das séries temporais). Para cada boia, usa os registros pareados de todos os anos.
   - **Saída**: Um gráfico de dispersão por boia (`validacao_hs_{boia}.png`), com $H_s$ calculado no eixo horizontal, `WVHT` no eixo vertical e a reta $y = x$. Os pontos são coloridos pela densidade de registros (escala logarítmica). Cada figura indica o número de registros pareados ($N$), o erro médio (média de $H_s - \mathrm{WVHT}$), o RMSE e o coeficiente de correlação de Pearson ($r$).
   - **Requisito**: precisa dos `series_temporais_{boia}_{ano}.csv` com a coluna `height`, gerados pelo `analise.py` depois do `wind.py`.

6. **`espectro-reconstrucao/espectro-teste.py`**
   - **Função**: Laboratório numérico de validação controlada. Cria um espectro direcional artificial utilizando uma distribuição Gaussiana na frequência e um espalhamento cossenoidal focado em uma direção (90° Leste).
   - **Objetivo**: Aplica a engenharia reversa para extrair os coeficientes e testa o comportamento intrínseco dos algoritmos frente a dados perfeitos, permitindo diagnosticar limitações teóricas como o fenômeno de _peak-splitting_ e vazamento de energia.

7. **`espectro-reconstrucao/espectro_direcional.py`**
   - **Função**: Script de reconstrução bidimensional $S(f, \theta)$ para um instante específico (data e hora definidas em `data_alvo`), utilizando dados reais medidos pelas boias do NDBC. Os espectros são registrados nos minutos 10 e 40 de cada hora.
   - **Modelagem**: Processa as matrizes de energia para cada uma das 47 frequências em todo o círculo trigonométrico (malha de 1°, de 0° a 360°; o ponto de 360° repete o de 0° apenas para fechar o gráfico polar) aplicando simultaneamente três abordagens: a **Expansão Linear de Fourier** (2ª ordem truncada), o **MEM de Lygre e Krogstad** (entropia de Burg) e o **MEM de Hashimoto e Kobune** (entropia de Shannon, resolvida por Newton com busca de passo de Armijo). Frequências cujos momentos não são realizáveis (condição de viabilidade na seção de fundamentação teórica) ficam como `NaN` nos MEM e aparecem em branco.
   - **Integração com o Vento**: Como os registros de vento e de espectro não ocorrem nos mesmos minutos, o vento correspondente é localizado por proximidade temporal com `pd.merge_asof` (direção `nearest`, tolerância de 20 minutos). Caso não exista vento válido dentro da tolerância, o script informa a ausência.
   - **Output**: Renderiza mapas de calor coloridos (`contourf` polar em coordenadas geográficas/náuticas) com os três métodos em painéis lado a lado, usando os mesmos níveis de cores (do menor ao maior valor entre os três) e uma única barra de cores, com a direção e a velocidade do vento indicadas na figura. Os títulos incluem a boia e a localidade. Gera também um gráfico cartesiano de $D(\theta)$ na frequência de pico, sobrepondo os três métodos e uma linha vertical na direção do vento. O eixo vertical está em 1/grau.

8. **`espectro-reconstrucao/espectro_direcional_data_especifica.py`**
   - **Função**: Reconstrução bidimensional $S(f, \theta)$ da média diária de um dia escolhido (`dia_alvo` e `mes_alvo`), aplicando os três métodos (Fourier, MEM de Lygre e Krogstad e MEM de Hashimoto e Kobune).
   - **Média dos Momentos**: A média é calculada sobre os momentos complexos de cada registro ($c_1 = r_1e^{i\alpha_1}$ e $c_2 = r_2e^{2i\alpha_2}$), ponderados pela densidade de energia `w`. Registros com valores nulos recebem peso zero. Os detalhes estão na seção de fundamentação teórica.
   - **Verificação**: Exibe a integral de $D(\theta)$ em cada frequência pela regra dos trapézios (`np.trapezoid`), que deve resultar em 1 para os métodos.
   - **Output**: Gera os mapas polares da média diária e o gráfico cartesiano de $D(\theta)$ na frequência de pico, com a boia e a localidade nos títulos. Nestes dois gráficos, $D(\theta)$ e a densidade de energia estão em radianos (1/rad e m²/Hz/rad), enquanto os gráficos de instante específico usam graus.

9. **`espectro-reconstrucao/espectro_direcional_estacoes.py`**
   - **Função**: Reconstrução bidimensional $S(f, \theta)$ média para cada estação do ano do Hemisfério Norte (Inverno, Primavera, Verão e Outono), utilizando a mesma média ponderada dos momentos complexos do script diário e os três métodos.
   - **Inverno**: O inverno de um ano $Y$, para o hemisfério norte, é composto por dezembro de $Y-1$, janeiro e fevereiro de $Y$. Dezembro de $Y$ pertence ao inverno seguinte e não é incluído. Caso os dados de $Y-1$ não estejam disponíveis localmente, o script tenta baixá-los com `baixar_dados`. Se o ano anterior não existir no servidor, o inverno é calculado apenas com janeiro e fevereiro, e o título da figura indica essa limitação.
   - **Output**: Gera uma figura com os três mapas polares (Fourier, MEM de Lygre e Krogstad e MEM de Hashimoto e Kobune) para cada estação, com a boia, a localidade e o período utilizado (meses e ano) no título, por exemplo "Primavera mar a mai/2023". As unidades são as mesmas do script diário (rad).

10. **`valida-reconstrucao/teste_de_espectro_wavespectra.py`**
    - **Função**: Verifica a reconstrução de Fourier contra a biblioteca [`wavespectra`](https://github.com/wavespectra/wavespectra), que lê os mesmos cinco arquivos `.txt.gz` originais com `read_file` e reconstrói $S(f,\theta)$ com `construct_spectra` (Fourier truncado na 2ª ordem, malha de 1°). A biblioteca não implementa MEM.
    - **Tratamento dos dados**: remove duplicatas, troca o código de ausência `999` por `NaN`, alinha os cinco arquivos nos mesmos horários e aplica o fator $0.01$ a $r_1$ e $r_2$, conferindo que o máximo de $r_1$ não ultrapassa 1 (os arquivos de direção não são alterados em `99`).
    - **Verificação numérica**: calcula a maior diferença absoluta entre o espectro obtido pela rotina própria de Fourier e o da biblioteca. Para a boia 41004 em 01/01/2025 às 09:10 UTC, a diferença máxima foi de $2.43\times10^{-17}$ m²/Hz/grau, frente a um pico de $3.94\times10^{-2}$ m²/Hz/grau, isto é, da ordem do erro de arredondamento.
    - **Output**: mapa polar `espectro_wavespectra.png`, que pode usar os mesmos níveis de cores do mapa de Fourier da reconstrução direcional do mesmo instante.

11. **`era5/era5-baixar-ano.py`**
    - **Função**: Baixa do *Climate Data Store* (CDS) o espectro direcional bidimensional do ERA5 (conjunto `reanalysis-era5-complete`, *stream* de ondas, parâmetro 251.140) no ponto de grade de cada boia, de 3 em 3 horas, de 1º de janeiro a 31 de dezembro do ano escolhido. O ano é pedido em blocos de até 10 dias, salvos em `era5-{boia}-{ano}-3em3h/` como `.grib`. Blocos já baixados não são pedidos de novo, e o *download* é gravado primeiro como `.tmp`, de modo que um arquivo incompleto nunca fica com o nome final.
    - **Fila e erros**: Quando o CDS informa fila cheia, o script espera 10 minutos e tenta de novo; erros de rede são repetidos até 5 vezes; erros do pedido (por exemplo, limite de custo ou acesso negado) interrompem o script. No fim, lista os blocos que falharam.
    - **Opções**: `--lista` mostra os pedidos sem baixar nada; `--parte 1/2` e `--parte 2/2` dividem os pedidos para rodar em dois terminais.
    - **Requisito**: conta no CDS, com a chave no arquivo `~/.cdsapirc`. Esse arquivo é pessoal e **não** deve ser colocado no repositório (está no `.gitignore`).

12. **`era5/decodifica_anos.py`**
    - **Função**: Lê os `.grib` do ano de cada boia com `xarray` (motor `cfgrib`) e salva um `.npz` por boia (`era5_{boia}_{ano}_01_3h.npz`) com o espectro `S` (tempo × direção × frequência, em m²·s·rad⁻¹), as frequências, as direções e os horários.
    - **Ponto de grade**: Em cada arquivo, usa o ponto de grade mais próximo da boia que tenha dados. Arquivos baixados com uma área maior (mais de um ponto) são tratados da mesma forma. Se arquivos diferentes resultarem em pontos diferentes, o script avisa.
    - **Conversão**: Os valores do ERA5 vêm em $\log_{10}$ e são convertidos com $S = 10^x$; os valores ausentes são substituídos por zero (ver "Decodificação do espectro do ERA5", abaixo). As direções, que no ERA5 indicam para onde a onda vai, são somadas a 180° e reordenadas, ficando na mesma convenção do NDBC (de onde a onda vem).
    - **Conferência**: Imprime o número de arquivos, o número de horários (o esperado é $8 \times 365$ ou $8 \times 366$), o passo entre horários, a porcentagem de células vazias e a faixa de $H_s$.
    - **Uso**: `python era5/decodifica_anos.py` decodifica as três boias; `python era5/decodifica_anos.py 46080` decodifica só a boia indicada.

13. **`era5/compara_hs_ano.py`**
    - **Função**: Compara o $H_s$ do ERA5 com o $H_s$ calculado a partir do espectro da boia, no ano inteiro. O $H_s$ do ERA5 é obtido somando as 24 direções ($\Delta\theta = 15° = \pi/12$ rad) e integrando em frequência pela regra do trapézio; o da boia, como no `analise.py`.
    - **Pareamento**: Cada horário do ERA5 recebe o registro da boia mais próximo no tempo (`pd.merge_asof`, tolerância de 20 minutos).
    - **Saída**: Imprime $N$, erro médio (ERA5 − boia), RMSE, $r$ e os máximos, na faixa completa e na faixa de frequências comum às duas grades ($0.0345$ a $0.485$ Hz). Gera, para cada boia, a dispersão (`dispersao_hs_era5_{boia}_ano.png`) e a série temporal (`serie_hs_era5_{boia}_ano.png`), com a localidade e as coordenadas da boia no título.
    - **Uso**: `python era5/compara_hs_ano.py` ou, para algumas boias, `python era5/compara_hs_ano.py 41004 41040`.

14. **`era5/reconstrucao_espectro.py`**
    - **Função**: Compara, em um instante escolhido (`boia_id`, `ano` e `instante` no cabeçalho), o espectro direcional do ERA5 com o da boia reconstruído pelo MEM de Hashimoto e Kobune.
    - **Comparação**: O espectro da boia é integrado em frequência (regra do trapézio) na faixa comum de $0.0345$ a $0.485$ Hz, e a distribuição angular, calculada a cada 1°, é agrupada em setores de 15°, a resolução do ERA5. Para cada um, calcula a fração de energia por setor, a direção média (média circular, com `atan2`) e o setor de maior energia.
    - **Saída**: Mapas polares lado a lado (`polar_era5_vs_boia_{boia}_{AAAAMMDD_HHMM}.png`), com a mesma escala de cores, e a energia por setor (`direcao_era5_vs_boia_{boia}_{AAAAMMDD_HHMM}.png`). No mapa polar, o ERA5 é interpolado (*spline* bicúbica em $\log f$ e $\theta$) apenas para a visualização; os números são calculados sobre a grade original.

15. **`era5/compara_distribuicao_conjunta_era5.py`**
    - **Função**: Faz o histograma 2D de $(H_s, T_p)$ da boia e do ERA5 nos mesmos instantes (pareamento de 20 minutos), no ano do ERA5 de cada boia. As duas figuras de cada boia usam as caixas de $T_p$ das frequências do ERA5, e todas as figuras usam a mesma escala de cores e os mesmos eixos, por isso as três boias são processadas juntas.
    - **Saída**: Imprime a fração dos instantes dentro do retângulo do conjunto sintético, as frações com $H_s < 1$ m e $T_p < 5$ s e a esbeltez mediana e máxima. Gera `hist2d_pareado_boia_{boia}_{ano}.png` e `hist2d_pareado_era5_{boia}_{ano}.png`.

16. **`distribuicao-conjunta/distribuicao_conjunta_hs_tp.py`**
    - **Função**: Histograma 2D de $(H_s, T_p)$ de cada boia com todos os anos (ou só o ano do ERA5, com `SO_ANO_ERA5 = True`), com cor em escala logarítmica, a mesma escala de cores e os mesmos eixos nas três boias.
    - **Caixas**: $H_s$ em caixas de 0.25 m; $T_p$ com uma caixa por valor possível ($T_p = 1/f$), com as bordas nos pontos médios entre valores vizinhos (ver "Distribuição conjunta", abaixo).
    - **Cobertura sintética**: Desenha o retângulo $1 \le H_s \le 6$ m, $5 \le T_p \le 15$ s, que delimita o conjunto de treinamento do FNO, e imprime a fração dos registros dentro dele e de que lado ficam os de fora. Desenha também curvas de esbeltez constante e a esbeltez máxima observada.
    - **Saída**: `hist2d_hs_tp_{boia}_{anos}.png`.

17. **`distribuicao-conjunta/bimodalidade_hs_tp.py`**
    - **Função**: Classifica cada registro das boias como bimodal ou não (critério em "Registros bimodais", abaixo) e faz o histograma 2D de $(H_s, T_p)$ em que a cor é a fração de registros bimodais da caixa (escala de 0 a 1, mesmos eixos nas três boias). Caixas com menos de 10 registros ficam em branco.
    - **Saída**: Imprime o total de registros, o número e a fração de bimodais e as frações dentro e fora do retângulo do conjunto sintético. Gera `bimodal_hs_tp_{boia}_{anos}.png`.
    - **Dados**: lê `dados/{boia}_{ano}/dados_{boia}_{ano}.pkl` a partir da variável `BASE`; anos sem arquivo são pulados.

18. **`distribuicao-conjunta/teste_bimodalidade_sintetico.py`**
    - **Função**: Testa os critérios de bimodalidade em espectros sintéticos cuja resposta é conhecida, nas 47 frequências do NDBC: espectros JONSWAP com um pico e somas de dois JONSWAP com períodos diferentes. A cada espectro é aplicado um ruído $\chi^2_\nu/\nu$ (com $\nu$ graus de liberdade, variável `GL`) e arredondamento para duas casas decimais, como nos arquivos do NDBC.
    - **Saída**: Imprime, para cada critério (só altura com 20%, só altura com 40% e o critério com vale e separação em frequência), a porcentagem de espectros com um pico chamados de bimodais e a de espectros com dois picos detectados.

19. **`distribuicao-conjunta/mapa_boias.py`**
    - **Função**: Mapa-múndi (projeção de Robinson, com `cartopy`) com a posição das três boias, o nome da localidade e as coordenadas. Salva `mapa_boias.png` e `mapa_boias.pdf`. Na primeira execução, o `cartopy` baixa os contornos dos continentes, o que exige internet.

---

## Fundamentação Teórica dos Métodos Reconstruídos

Em cada frequência, as boias fornecem apenas os dois primeiros coeficientes de Fourier da distribuição direcional $D(\theta)$, com $`\int_0^{2\pi} D(\theta)\,d\theta = 1`$:

$$ c_1 = \int_0^{2\pi} D(\theta)\,e^{i\theta}\,d\theta = r_1 e^{i\alpha_1}, \quad c_2 = \int_0^{2\pi} D(\theta)\,e^{2i\theta}\,d\theta = r_2 e^{2i\alpha_2} $$

Qualquer $D$ que satisfaça essas igualdades é compatível com os dados, e cada método abaixo escolhe uma solução diferente. As direções seguem a convenção do NDBC: de onde a onda vem, medida em sentido horário a partir do Norte.

### Expansão da Série de Fourier (Truncada)

Assume que o espalhamento direcional pode ser aproximado por uma combinação linear suave de harmônicos senoidais. Devido às limitações físicas de medição das boias triaxiais, a série é cortada (**truncada**) na segunda ordem:

```math
D_{\text{fourier}}(\theta) = \frac{1}{\pi} \left[ \frac{1}{2} + r_1\cos(\theta - \alpha_1) + r_2\cos(2(\theta - \alpha_2)) \right]
```

- **Limitações**: Apresenta baixa resolução angular (gerando borrões largos ao redor do pico) e sofre com oscilações numéricas que produzem **energias negativas artificiais**, violando leis físicas básicas. Por ser linear, sua integral é sempre igual a 1, mesmo quando os momentos de entrada são inconsistentes, de modo que o método não sinaliza esse tipo de problema.

### Método da Máxima Entropia (MEM) de Lygre e Krogstad

Abordagem estatística baseada na entropia de Burg. Busca a distribuição direcional mais aleatória e menos tendenciosa possível para os componentes desconhecidos, vinculada estritamente aos 4 momentos medidos pela boia. É calculada de forma complexa resolvendo as equações de Yule-Walker:

```math
D_{\text{MEM}}(\theta) = \frac{1}{2\pi} \frac{1 - \phi_1 c_1^* - \phi_2 c_2^*}{\left|1 - \phi_1 e^{-i\theta} - \phi_2 e^{-2i\theta}\right|^2}
```

com

```math
\phi_2 = \frac{c_2 - c_1^2}{1 - |c_1|^2}, \qquad \phi_1 = c_1 - \phi_2\,c_1^*
```

- **Vantagens**: Proporciona altíssima resolução angular (picos extremamente estreitos e focados) e reproduz exatamente os momentos medidos. O denominador, por ser um módulo elevado ao quadrado, nunca é negativo.
- **Limitações**: O sinal de $D_{\text{MEM}}$ é determinado pelo numerador. Quando os momentos não são fisicamente realizáveis, isto é, quando nenhuma distribuição direcional real poderia produzi-los ($|c_2 - c_1^2| > 1 - |c_1|^2$), o numerador torna-se negativo e a curva inteira é invertida, com integral igual a $-1$. Além disso, para espalhamentos unimodais com $r_2$ baixo em relação a $r_1$, o método pode dividir um único pico em dois (_peak-splitting_), de modo que um pico duplo no MEM não comprova, isoladamente, a existência de um mar bimodal. Esse efeito foi observado em 31–46% dos registros, na frequência de pico, dos casos testados (41004/2023, 46080/2023 e 41040/2020), e também no espectro sintético do `espectro-teste.py`.

### Método da Máxima Entropia de Hashimoto e Kobune

Usa o mesmo princípio, mas maximiza a entropia de Shannon, $`H_S = -\int D\ln D\,d\theta`$, sujeita aos mesmos 4 momentos. A solução é uma distribuição exponencial, sempre positiva e suave:

```math
D(\theta) = \frac{1}{Z(\boldsymbol{\lambda})}\exp\!\big[-\boldsymbol{\lambda}\cdot\boldsymbol{\varphi}(\theta)\big], \qquad \boldsymbol{\varphi} = (\cos\theta,\ \sin\theta,\ \cos 2\theta,\ \sin 2\theta)
```

em que $`Z(\boldsymbol{\lambda}) = \int_0^{2\pi}\exp[-\boldsymbol{\lambda}\cdot\boldsymbol{\varphi}]\,d\theta`$ normaliza a distribuição. Não há fórmula fechada para os quatro multiplicadores $\boldsymbol{\lambda}$: eles são obtidos resolvendo o problema dual, convexo,

```math
\min_{\boldsymbol{\lambda}}\ F(\boldsymbol{\lambda}) = \ln Z(\boldsymbol{\lambda}) + \boldsymbol{\lambda}\cdot\mathbf{m}, \qquad \mathbf{m} = \big(\mathrm{Re}\,c_1,\ \mathrm{Im}\,c_1,\ \mathrm{Re}\,c_2,\ \mathrm{Im}\,c_2\big)
```

- **Algoritmo** (função `mem_shannon`): parte de $\boldsymbol{\lambda}=\mathbf{0}$ (distribuição uniforme), calcula o gradiente $\mathbf{m} - E[\boldsymbol{\varphi}]$ e o hessiano (matriz de covariância de $\boldsymbol{\varphi}$), dá o passo de Newton com busca de passo de Armijo (reduz o passo pela metade até $F$ diminuir o suficiente) e para quando $\max|\mathbf{m}-E[\boldsymbol{\varphi}]| < 10^{-10}$, com no máximo 200 iterações. O máximo do expoente é subtraído antes de exponenciar, para evitar _overflow_.
- **Método adotado**: é o método adotado para as análises deste projeto. Fourier e MEM de Lygre e Krogstad são mantidos como comparação.

### Viabilidade dos Momentos

Nem todo par $(c_1, c_2)$ medido corresponde a uma distribuição não negativa. Isso só ocorre quando
$$|c_1| < 1 \quad \text{e} \quad |c_2 - c_1^2| < 1 - |c_1|^2$$
Quando a condição não vale (por ruído do instrumento ou arredondamento dos arquivos), o método de Lygre e Krogstad devolve densidades negativas sem avisar e o de Hashimoto e Kobune não converge. Nesses casos a frequência é marcada como `NaN` nos dois MEM, aparece em branco nos gráficos e é listada no terminal.

### Média Temporal dos Parâmetros Direcionais

Os parâmetros $r$ e $\alpha$ não são independentes: juntos formam os momentos complexos $c_1 = r_1e^{i\alpha_1}$ e $c_2 = r_2e^{2i\alpha_2}$. Calcular a média de $r$ e de $\alpha$ separadamente superestima a concentração direcional quando a direção varia ao longo do período, o que pode gerar momentos não realizáveis. Por isso, as médias diária e sazonal são calculadas sobre os momentos complexos, ponderados pela densidade de energia:

```math
\bar{c}_n = \frac{\sum w \, c_n}{\sum w}
```

Esse procedimento equivale a calcular a média do espectro direcional $S(f, \theta)$ e garante que os momentos médios sejam sempre realizáveis. Depois, $r_1 = |\bar{c}_1|$, $\alpha_1 = \arg \bar{c}_1$, $r_2 = |\bar{c}_2|$ e $\alpha_2 = \tfrac{1}{2}\arg \bar{c}_2$.

Uma média diária ou sazonal soma espectros de instantes diferentes: dois picos na média podem vir de sistemas que ocorreram em dias distintos, sem nunca terem coexistido. A coexistência de sistemas de ondas (por exemplo, vaga e marulho) só pode ser identificada no espectro de um único instante.

### Validação de $H_s$ contra o `WVHT` (`valida_hs.py`)

O erro médio, o RMSE e o coeficiente de correlação de Pearson são calculados sobre os $N$ registros pareados:

```math
\text{erro médio} = \frac{1}{N}\sum_{i=1}^{N}\left(H_{s,i} - \mathrm{WVHT}_i\right), \qquad \mathrm{RMSE} = \sqrt{\frac{1}{N}\sum_{i=1}^{N}\left(H_{s,i} - \mathrm{WVHT}_i\right)^2}
```

### Decodificação do espectro do ERA5

O espectro bidimensional do ERA5 tem 24 direções e 30 frequências. A primeira frequência é $0.03453$ Hz e cada uma é a anterior multiplicada por 1,1:

```math
f_n = 0.03453 \times 1.1^{\,n-1}, \qquad n = 1, \dots, 30
```

Os valores são armazenados como $\log_{10}$ da densidade. Segundo a documentação do ERA5 ([ERA5: data documentation](https://confluence.ecmwf.int/display/CKB/ERA5%3A+data+documentation), seção "Decoding 2D wave spectra in GRIB"), as células sem valor correspondem a pontos de terra ou a valores pequenos, abaixo de um limiar, que foram descartados; por isso, são substituídas por zero. O valor do limiar não é informado. O espectro em frequência é

```math
E(f) = \sum_{k=1}^{24} S(f, \theta_k)\,\Delta\theta, \qquad \Delta\theta = \frac{\pi}{12}
```

### Distribuição conjunta de $(H_s, T_p)$

Como $T_p = 1/f_p$, o período de pico só assume os valores $T_k = 1/f_k$ das frequências do NDBC (ou do ERA5). Cada valor tem a sua caixa, com as bordas nos pontos médios entre valores vizinhos:

```math
b_k = \frac{T_k + T_{k+1}}{2}
```

A esbeltez de cada registro é calculada com o comprimento de onda de águas profundas no período de pico:

```math
\varepsilon = \frac{H_s}{L_p}, \qquad L_p = \frac{g\,T_p^2}{2\pi}
```

### Registros bimodais

Os picos do espectro $E(f)$ de cada registro são localizados com `scipy.signal.find_peaks`. Sendo $p_0$ o pico mais alto, o registro é considerado bimodal se existe outro pico $p$ que satisfaz as três condições:

```math
E(f_p) \ge 0.20\,E(f_{p_0}), \qquad
\frac{\max(f_p, f_{p_0})}{\min(f_p, f_{p_0})} \ge 1.3, \qquad
\min_{f \text{ entre } f_p \text{ e } f_{p_0}} E(f) \le 0.50\,E(f_p)
```

A primeira é o limiar de altura; a segunda exige que os dois picos estejam separados em frequência; a terceira exige um vale entre eles. Os valores 0.50 e 1.3 são escolhas deste trabalho e podem ser alterados no cabeçalho do script (`FRAC_ALTURA`, `FRAC_VALE` e `RAZAO_FREQ_MIN`).

---

## Como Executar as Rotinas

Os códigos estão preparados para operar sequencialmente de forma automatizada. Garanta que o ambiente possua as bibliotecas `pandas`, `numpy` e `matplotlib` devidamente instaladas (para o `teste_de_espectro_wavespectra.py`, também `xarray` e `wavespectra`). Em cada script, o ID da boia e o ano são definidos no cabeçalho (`id_boia` e `year`). Todos os dados são salvos e lidos na pasta `dados/{boia}_{ano}/`, relativa à pasta de onde os scripts são executados. Como os scripts estão em subpastas, execute-os a partir da pasta raiz do repositório, indicando a subpasta no comando; assim, todos leem e gravam na mesma pasta `dados/`:

1. Altere o ID da boia e o ano desejado no cabeçalho do script de automação e execute o download/limpeza:
   ```bash
   python baixa-dados-boias/download_arquivos.py
   ```
2. Baixe e trate os dados de vento e o `WVHT` da mesma boia e ano (necessário antes do `analise.py`):
   ```bash
   python baixa-dados-boias/wind.py
   ```
3. Processe a matemática das séries temporais integradas de altura e período:
   ```bash
   python baixa-dados-boias/analise.py
   ```
4. Gere as análises gráficas estatísticas de histogramas (todos os anos da boia):
   ```bash
   python histogramas/histogramas.py
   ```
5. Compare o $H_s$ calculado com o `WVHT` do NDBC (um gráfico por boia):
   ```bash
   python histogramas/valida_hs.py
   ```
6. Para simular e validar os códigos no ambiente controlado do laboratório sintético:
   ```bash
   python espectro-reconstrucao/espectro-teste.py
   ```
7. Para renderizar os mapas de calor polares e comparar os três métodos direcionais com dados reais do oceano em um instante específico:
   ```bash
   python espectro-reconstrucao/espectro_direcional.py
   ```
8. Para a reconstrução direcional média de um dia específico:
   ```bash
   python espectro-reconstrucao/espectro_direcional_data_especifica.py
   ```
9. Para a reconstrução direcional média de cada estação do ano:
   ```bash
   python espectro-reconstrucao/espectro_direcional_estacoes.py
   ```
10. Para conferir a reconstrução de Fourier com a biblioteca `wavespectra`:
    ```bash
    python valida-reconstrucao/teste_de_espectro_wavespectra.py
    ```

11. Para baixar o ERA5 do ano de cada boia (exige conta no CDS e o `~/.cdsapirc`):
    ```bash
    python era5/era5-baixar-ano.py
    ```
12. Para decodificar os `.grib` em um `.npz` por boia:
    ```bash
    python era5/decodifica_anos.py
    ```
13. Para comparar o $H_s$ do ERA5 com o das boias:
    ```bash
    python era5/compara_hs_ano.py
    ```
14. Para comparar o espectro direcional do ERA5 com o da boia em um instante (definido no cabeçalho):
    ```bash
    python era5/reconstrucao_espectro.py
    ```
15. Para o histograma 2D pareado de boia e ERA5:
    ```bash
    python era5/compara_distribuicao_conjunta_era5.py
    ```
16. Para a distribuição conjunta de $(H_s, T_p)$ e a cobertura do conjunto sintético:
    ```bash
    python distribuicao-conjunta/distribuicao_conjunta_hs_tp.py
    ```
17. Para os registros bimodais e o teste do critério em espectros sintéticos:
    ```bash
    python distribuicao-conjunta/bimodalidade_hs_tp.py
    python distribuicao-conjunta/teste_bimodalidade_sintetico.py
    ```
18. Para o mapa das boias:
    ```bash
    python distribuicao-conjunta/mapa_boias.py
    ```

Os scripts do ERA5 e da distribuição conjunta precisam também de `scipy`, `xarray`, `cfgrib` e `cdsapi` (e `cartopy`, para o mapa). Eles foram desenvolvidos com os dados em `~/Desktop/ic/era5` (ERA5) e `~/Desktop/ic/espectral-wave-data/spectral-wave-data-analysis-main/dados` (boias); para usar em outra máquina, ajuste as variáveis de caminho no cabeçalho de cada script (`base`, `base_era`, `base_dados`, `BASE` ou os caminhos de `npz` e `pkl`). Os arquivos de dados (`.grib`, `.npz`, `.nc`) não são incluídos no repositório.
