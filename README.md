# landau-geant4

Simulazione Monte Carlo in **Geant4** (multithreading, batch mode) dedicata allo studio della distribuzione di perdita di energia di **Landau-Vavilov** in un telescopio di rivelatori sottili al Silicio (`3 × 200 µm`), con post-processing e fit **Langaus** in Python.

Il progetto include il confronto sperimentale tra le configurazioni di trigger di laboratorio con **2 piani funzionanti** (misura sul Piano 1 vs misura sul Piano 2 con trigger `P1 & P2`) rispetto al **riferimento ideale a 3 piani** (trigger su `P1` e `P3`, misura sul piano centrale `P2`), usando una sorgente realistica $^{90}\text{Sr}/^{90}\text{Y}$ in equilibrio secolare.

---

## Struttura del Repository

```text
landau-geant4/
├── sim/                     # Progetto C++ Geant4 (CMakeLists.txt, include/, src/)
├── macros/                  # Macro Geant4 per MIP (2.28 MeV) e sorgente 90Sr/90Y
├── analysis/                # Script Python di sanity-check, fit Langaus e grafici
├── docker/                  # Dockerfile e docker-compose.yml (Micromamba + Geant4)
├── output/                  # Cartella di output per ntuple .csv/.root e grafici (gitignored)
└── GUIDA_SIMULAZIONE.md     # Documentazione dettagliata su fisica, geometria e codice
```

---

## Specifiche Fisiche Principali

- **Geometria parametrizzata** (`sim/include/DetectorConfig.hh` e `DetectorMessenger`):
  - World in aria (`G4_AIR`, `20 × 20 × 30 cm³`).
  - 3 piani paralleli di Silicio (`G4_Si`), spessore `200 µm`, area attiva `10 × 10 mm²`, pitch `10 mm` lungo $+z$ (`P1` a `z = 0 mm`, `P2` a `z = 10 mm`, `P3` a `z = 20 mm`).
  - Sorgente a `z = -20 mm` (`2 cm` a monte di `P1`).
- **Physics List**:
  - `G4EmStandardPhysics_option4` + `G4DecayPhysics` + `G4RadioactiveDecayPhysics`.
  - `G4Region` dedicata (`SiPlanesRegion`) con production cut a `10 µm` (soglia minima `250 eV`) per modellare accuratamente raggi delta e coda di Landau-Vavilov.
- **Sorgente $^{90}\text{Sr}/^{90}\text{Y}$**:
  - Equilibrio secolare (`50% 90Sr + 50% 90Y` a riposo) via `G4GeneralParticleSource`.
  - Soppressione dello ione figlio `90Y` (`/sim/killDaughterY90 true`) per evitare pileup artificiale nello stesso evento e filtro conico non polarizzato (`/sim/setDecayConeAngle 25 deg`).
- **Output evento-per-evento**:
  - Ntupla `.csv` (o `.root` cambiando estensione) con colonne `event_id, edep_p1_keV, edep_p2_keV, edep_p3_keV` (salvati solo eventi con `edep > 0` su almeno un piano). Coincidenze, soglie e rumore elettronico vengono applicati interamente offline in Python.

---

## Requisiti e Avvio Rapido

### Opzione A — Ambiente Conda precompilato (`conda-forge`)

```bash
# 1. Creazione ambiente isolato con Geant4 precompilato
conda create -y -n geant4 -c conda-forge --override-channels geant4 cmake ninja cxx-compiler

# 2. Compilazione out-of-source in sim/build/
conda run --no-capture-output -n geant4 bash -c \
  'cmake -S sim -B sim/build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build sim/build -j'

# 3. Esecuzione simulazioni (test rapido o alta statistica)
conda run --no-capture-output -n geant4 ./sim/build/landau_sim macros/run_mip_2280keV.mac
conda run --no-capture-output -n geant4 ./sim/build/landau_sim macros/run_sr90_highstat.mac
```

### Opzione B — Container Docker (Micromamba + `conda-forge`)

```bash
docker compose -f docker/docker-compose.yml build
docker compose -f docker/docker-compose.yml run --rm geant4 bash -c \
  'cmake -S sim -B sim/build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build sim/build -j'
docker compose -f docker/docker-compose.yml run --rm geant4 ./sim/build/landau_sim macros/run_sr90_highstat.mac
```

---

## Analisi in Python (`analysis/`)

Richiede `numpy`, `scipy` (`>= 1.15` per `scipy.stats.landau`) e `matplotlib`:

```bash
# Sanity-check rapido su qualsiasi dataset .csv generato in output/
python analysis/sanity_check.py --input output/sr90_highstat --save-plot output/sanity_sr90.png

# Studio completo (fit Langaus vs Gauss, confronto trigger P1 vs P2 vs ideale 3 piani, scan soglia/rumore)
python analysis/langaus_study.py --sr90 output/sr90_highstat --mip output/mip_highstat --out-dir output

# Grafici essenziali (PNG 300 dpi + PDF vettoriale) per la relazione di laboratorio
python analysis/report_plots.py --input output/sr90_highstat --out-dir output/relazione
```

Per tutti i dettagli fisici, la spiegazione dei file C++/Python e l'interpretazione dei grafici, consulta [GUIDA_SIMULAZIONE.md](GUIDA_SIMULAZIONE.md).
