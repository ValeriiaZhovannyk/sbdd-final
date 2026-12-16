Віртуальний скринінг TSSK6 (Enamine, 10694 ліганди)

screen_TSSK6_clean.csv  - скори Vina для всіх лігандів, без дублікатів
screen_TSSK6_top50.csv  - 50 найкращих за скором
poses/                  - пози, по 3 моди на ліганд, формат PDBQT

Умови запуску:
  AutoDock Vina 1.2.5
  бокс TSSK6_p8.box.txt (padding 8)
  exhaustiveness 8, num_modes 3, energy_range 3, seed 42, --cpu 1 на ліганд

Застереження: ранжувати лише за скором Vina ненадійно (контроль на CDK2).
Топ-хіти треба передокати на exhaustiveness 32.
