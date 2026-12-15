# Population

```julia
C = fetch_census_population()          # federal censuses 1850–2000 per commune (extent of 2000): bfs, name, year, date, pop
g = communes_on_grid(x, y)             # BFS number of the commune of each cell (boundaries of 1 January 2001)
S = fetch_statpop(2025)                # STATPOP: inhabitants per hectare (cell centres E, N in LV95 km)
B = fetch_buildings("VS")              # building register (GWR): position, year / period of construction, category, dwellings
```

All four come from the Federal Statistical Office (BFS/OFS) and may be used freely with the source given.

- **Censuses:** the population of every commune at the federal censuses of 1850 to 2000 (table `px-x-4004000000_101`). The
  earlier counts are brought to the communes of 2000, whose boundaries are those of 1 January 2001 (two Valais communes,
  Grafschaft and Guttet-Feschel, were formed during 2000). Valais had 148 319 inhabitants on 1 December 1941 and 159 178
  on 1 December 1950.
- **STATPOP:** the permanent resident population per hectare, every year since 2010. Cells of 1 to 3 inhabitants are
  given as 3 for data protection: in 2025 the hectares of the Valais communes add up to 381 187 inhabitants, 1.3 % more
  than the 376 113 of the communes.
- **Building register:** today's buildings, with the year (`built`) or the period (`first`–`last`) of construction.
  Demolished buildings are missing.

## The Rhône valley in 1946 and today

No census before 1990 is resolved below the commune. The map of January 1946 spreads the population of each commune,
interpolated between the censuses of 1941 and 1950, over its residential buildings of today that were built before 1946,
in proportion to their dwellings. It misses the buildings demolished since, mostly in the towns, and puts a share of the
population into former mayens and barns that now count as dwellings. The figure is made by
`figures/population/make_figure.jl`.

The maps show circles on cells of 500 m, and the close-ups of Sion–Sierre, where the population grew most (from 42 000 to
120 000 between E 2588–2608 and N 1116–1130), on cells of 200 m: their colour and area give the density. From 1946 to
2025 the population of the canton grew from 153 000 to 381 000, and the share living on the Quaternary fill of the
valleys (thicker than 20 m) rose from 19 % to 36 %. Along the valley (e), the inhabitants on the fill grew three- to
tenfold, more than 25-fold around Sion. swissBEDROCK maps no fill east of Visp, so Brig does not count there.

![Population of the Valais in 1946 and 2025](figures/population/population.jpg)
