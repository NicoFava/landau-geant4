# AGENTS.md — Regole Persistenti del Workspace `landau-geant4`

Questo file definisce i vincoli permanenti di build, fisica e analisi per tutte le sessioni di sviluppo su questo progetto.

## 1. Struttura del Progetto
- `docker/`: `Dockerfile` e `docker-compose.yml` per l'ambiente Geant4 isolato (Micromamba + `conda-forge`).
- `sim/`: sorgenti C++ Geant4 (`CMakeLists.txt`, `include/`, `src/`). La build deve essere **sempre out-of-source** in `sim/build/` (esclusa da git).
- `macros/`: file `.mac` Geant4 per test rapidi (MIP `2.28 MeV`) e run realistici (`90Sr/90Y`).
- `output/`: file di output `.csv` (o `.root`) e grafici diagnostici generati dalle simulazioni (esclusi da git).
- `analysis/`: script Python per sanity-check, fit Langaus e plot.

## 2. Vincoli di Ambiente e Build
- **Geant4 precompilato via Conda (`conda-forge`)**: compilare ed eseguire Geant4 tramite l'ambiente isolato `geant4` in `/home/fava/anaconda3/envs/geant4` (fuori dal workspace):
  ```bash
  # Configurazione e compilazione out-of-source
  /home/fava/anaconda3/condabin/conda run --no-capture-output -n geant4 bash -c \
    'cmake -S sim -B sim/build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build sim/build -j'

  # Esecuzione batch di una macro
  /home/fava/anaconda3/condabin/conda run --no-capture-output -n geant4 \
    ./sim/build/landau_sim macros/run_mip_2280keV.mac
  ```
  *(I file in `docker/` sono comunque presenti nel repository per portabilità futura su macchine con Docker.)*
- **NON compilare mai Geant4 dai sorgenti.**
- **Batch mode only**: nessuna dipendenza Qt/OpenGL richiesta o linkata in `CMakeLists.txt`.
- **Ambiente Python sull'host**: per gli script in `analysis/` usare l'ambiente Python già configurato sull'host. **NON creare nuovi virtual environment (`.venv`, `venv`, `conda`) dentro la cartella del progetto.**
- **Dataset Geant4 installati**: per ottimizzare lo spazio su disco sono conservati i dataset necessari alla physics list (`G4EMLOW`, `RadioactiveDecay`, `PhotonEvaporation`, `G4ENSDFSTATE`, `G4PII`) mentre sono rimossi i dataset neutronici/adronici/ottici non usati (`G4NDL`, `G4TENDL`, `G4PARTICLEXS`, `G4ABLA`, `G4INCL`, `G4REALSURFACE`, `G4SAIDDATA`).

## 3. Specifiche Fisiche della Simulazione (`sim/`)
- **Geometria parametrizzata** (`sim/include/DetectorConfig.hh` + `DetectorMessenger`):
  - World in aria (`G4_AIR`, default `20 cm × 20 cm × 30 cm`).
  - 3 piani paralleli di Silicio (`G4_Si`), spessore default `200 µm`, area attiva default `10 mm × 10 mm`, pitch default `10 mm` lungo $+z$ (`P1` a `z = 0 mm`, `P2` a `z = 10 mm`, `P3` a `z = 20 mm`).
  - Sorgente tipicamente a `z = -20 mm` (`2 cm` a monte di `P1`), diretta verso $+z$.
- **Physics List**:
  - `G4EmStandardPhysics_option4` + `G4DecayPhysics` + `G4RadioactiveDecayPhysics`.
  - `G4Region` dedicata (`SiPlanesRegion`) applicata ai piani di Silicio con production cut basso (`10 µm` per `gamma`, `e-`, `e+`, `proton`) e limite inferiore della tabella di produzione a `250 eV`, per descrivere correttamente i raggi delta e la coda di Landau-Vavilov.
- **Sorgente (`G4GeneralParticleSource` / GPS) e `90Sr/90Y`**:
  - `macros/run_mip_2280keV.mac`: elettroni monoenergetici `2.28 MeV` per validazione rapida (MPV atteso in `200 µm` Si: `~55–80 keV`).
  - `macros/run_sr90.mac`: equilibrio secolare (`50% 90Sr + 50% 90Y` a riposo). Per evitare il pileup artificiale tra i due decadimenti della catena (separati in realtà da `64 h`), usare `/sim/killDaughterY90 true` in `StackingAction`. Per limitare il tempo speso su eventi fuori accettanza, usare `/sim/setDecayConeAngle <angolo>` (es. `25 deg`) che scarta subito i prodotti emessi fuori cono senza introdurre pesi né bias dentro il rivelatore.

## 4. Scoring, Output e Analisi (`output/`, `analysis/`)
- **Multithreading attivo** (`G4RunManagerFactory::CreateRunManager`).
- **Ntupla evento-per-evento** tramite `G4AnalysisManager` (`.csv` di default, commutabile a `.root` cambiando l'estensione in `/analysis/setFileName`):
  - Colonne: `event_id`, `edep_p1_keV`, `edep_p2_keV`, `edep_p3_keV`.
  - Salvare solo gli eventi con almeno un piano con `edep > 0`.
- **Nota sul formato `.csv` in MT**: Geant4 non fa merge automatico dei `.csv` tra thread, quindi genera file per thread (`<prefix>_nt_edep_t0.csv`, `_t1.csv`, ...) con intestazioni commentate `#` e `event_id` globalmente univoci. Gli script in `analysis/` devono caricare e concatenare automaticamente tutti i file `_t*.csv` corrispondenti.
- **Analisi offline**: coincidenze tra piani (`P1`, `P1+P2`, `P1+P2+P3`), soglie energetiche e smearing gaussiano del rumore elettronico vanno applicati **solo offline in Python**, mai hardcodati nella simulazione Geant4.
