# Guida alla Simulazione Monte Carlo Geant4 e all'Analisi per la Relazione

Questa guida raccoglie in modo semplice e completo tutte le scelte fisiche, geometriche e di codice fatte nel progetto `landau-geant4`, pensata per capire esattamente cosa fa ogni parte del codice e saperlo spiegare chiaramente ai compagni di laboratorio e nella relazione.

---

## 1. Idea di fondo: perché simulazione unica + analisi offline

Il progetto è diviso in **due fasi completamente separate**:

```text
[1. Simulazione Geant4 (C++)]           [2. Analisi per la relazione (Python)]
  3 piani di Silicio (P1, P2, P3)   -->   output/sr90_highstat_nt_edep_t*.csv
  Sorgente 90Sr/90Y (2M decadimenti)       (event_id, edep_p1, edep_p2, edep_p3)
  Salva SOLO l'energia fisica vera                  |
  depositata in ogni piano (in keV)                 v
                                          analysis/report_plots.py
                                          Applica offline soglie di trigger,
                                          seleziona P1 vs P2 vs ideale 3 piani,
                                          fa il fit Langaus e salva i 3 grafici
                                          in output/relazione/
```

**Perché questa scelta?**
- Geant4 simula **solo la fisica pura** (interazione degli elettroni con aria e Silicio) e registra per ogni singolo evento l'energia realmente depositata nei tre piani: `(event_id, edep_p1_keV, edep_p2_keV, edep_p3_keV)`.
- Tutte le scelte "di laboratorio" (quali piani mettere in coincidenza, quale piano usare per la misura, la soglia del discriminatore, l'eventuale rumore elettronico) si applicano **offline in Python** sullo stesso file `.csv`, senza dover rilanciare ogni volta la simulazione.

---

## 2. Come sono state confrontate la misura su Piano 1, Piano 2 e il caso ideale a 3 piani

**Punto fondamentale da chiarire**: *non* abbiamo cambiato la geometria tra i vari casi né spento/rimosso piani in Geant4. Abbiamo fatto **una sola simulazione** con 3 piani paralleli (`P1`, `P2`, `P3`), e poi in Python abbiamo applicato 3 diverse logiche di trigger/lettura **sugli stessi identici dati**:

| Configurazione (in `report_plots.py`) | Condizione di trigger (offline) | Energia graficata | Significato fisico in laboratorio |
| :--- | :--- | :---: | :--- |
| **2 piani — Misura su `P1`** | `edep_p1 > 10 keV` **E** `edep_p2 > 10 keV` | `edep_p1` | Davanti a `P1` c'è solo aria; **`P2` è attivo a valle** e fa da trigger di uscita. |
| **2 piani — Misura su `P2`** | `edep_p1 > 10 keV` **E** `edep_p2 > 10 keV` | `edep_p2` | Davanti a `P2` c'è `P1` (`200 µm` Si, attivo come trigger d'ingresso); **ignoriamo `P3`**, quindi non c'è nessun controllo che l'elettrone esca da `P2`. |
| **Ideale 3 piani — Misura su `P2`** | `edep_p1 > 10 keV` **E** `edep_p3 > 10 keV` (e `edep_p2 > 0`) | `edep_p2` | `P1` (ingresso) e `P3` (uscita) fanno il trigger; **`P2` fa solo da misura** senza soglia di auto-trigger. |
| **Test 1 / 2 / 3 piani (`Fig. 1`)** | `edep_p1 > 10`, `edep_p2 > 10`, `edep_p3 > 10` (tripla) | `P1`, `P1+P2`, `P1+P2+P3` | Gli stessi elettroni attraversano `200`, `400` e `600 µm` di Silicio. |

### Perché `Misura su Piano 1` e `Misura su Piano 2` danno risultati diversi?

Quando nel setup a 2 piani si usa il trigger `P1 & P2`, **non è indifferente** quale dei due piani si manda all'acquisizione per costruire la curva di Landau:

1. **Se misuri su `P1` (con `P2` come trigger a valle)**:
   - Perché `P2` si accenda, l'elettrone deve aver **attraversato completamente `P1`** (`200 µm` di Si, che richiedono almeno `~220–250 keV` di energia cinetica) ed essere arrivato fino a `P2`.
   - Quindi `P2` elimina automaticamente quasi tutti gli elettroni molli del `90Sr` che si arresterebbero in `P1`. Gli elettroni che restano in `P1` sono tutti **particelle passanti** (quasi-MIP) che arrivano ancora ben collimate dalla sorgente.
   - Risultato: **`MPV = 62.1 keV`**, praticamente sovrapposto al caso ideale a 3 piani (`62.6 keV`, scarto **`-0.7%`** e `FWHM` identica: `39.6` vs `39.7 keV`).

2. **Se misuri su `P2` (con `P1` come trigger d'ingresso, senza lettura di `P3`)**:
   - Nessun rivelatore controlla che l'elettrone **esca** da `P2`. Succedono quindi tre cose contemporaneamente:
     - **Elettroni che si arrestano dentro `P2` (*stopping electrons*)**: elettroni che escono da `P1` con energia residua di `10–250 keV` rilasciano il 100% della loro energia in `P2`, creando un eccesso sia a basse energie (`10–35 keV`) sia nella coda alta (`>100 keV`).
     - **Multiple scattering in `P1`**: attraversando `200 µm` di Silicio in `P1`, l'elettrone viene deflesso e attraversa `P2` in diagonale (cammino effettivo $d/\cos\theta > 200\text{ µm}$).
     - **Salita $1/\beta^2$ della Bethe-Bloch**: avendo già perso `~60–100 keV` in `P1`, l'elettrone arriva in `P2` più lento, dove la perdita di energia media $\text{d}E/\text{d}x$ è più alta.
   - Risultato: **`MPV = 65.2 keV`** (**`+4.1%`** rispetto all'ideale) e distribuzione visibilmente allargata (`FWHM = 52.4 keV`) e deformata sulla coda destra.

---

## 3. Geometria e scelte fisiche della simulazione Geant4

### Geometria (`sim/include/DetectorConfig.hh` e `sim/src/DetectorConstruction.cc`)
Tutti i parametri sono centralizzati in `DetectorConfig.hh`:
- **World**: scatola di aria (`G4_AIR`) di `20 cm × 20 cm × 30 cm`.
- **3 piani paralleli di Silicio (`G4_Si`)**:
  - Spessore di ciascun piano: **`200 µm`** (`0.2 mm`)
  - Area attiva: **`20 mm × 20 mm`** (`2 cm × 2 cm`)
  - Distanza d'aria tra faccia e faccia: **`0.4 mm`** (passo centro-centro lungo $+z$: **`0.6 mm`**)
  - Posizioni lungo $z$:
    - Sorgente: **`z = -20 mm`** (`2 cm` prima di `P1`, disco di diametro `2 mm`)
    - Piano 1 (`P1`, `copyNo = 0`): **`z = 0.0 mm`**
    - Piano 2 (`P2`, `copyNo = 1`): **`z = +0.6 mm`**
    - Piano 3 (`P3`, `copyNo = 2`): **`z = +1.2 mm`**

### Fisica elettromagnetica e tagli di produzione (`sim/src/PhysicsList.cc`)
- **Physics list**:
  - `G4EmStandardPhysics_option4`: è il modulo elettromagnetico più accurato di Geant4 per rivelatori sottili (modello avanzato di fluttuazione $\text{d}E/\text{d}x$ di Landau-Vavilov e multiple scattering coulombiano con correzione di Mott).
  - `G4DecayPhysics` + `G4RadioactiveDecayPhysics`: gestiscono il decadimento $\beta^-$ reale di `90Sr` e `90Y` usando le tabelle nucleari ufficiali (`RadioactiveDecay`, `PhotonEvaporation`, `ENSDFSTATE`).
- **Taglio di produzione basso nel Silicio (`SiPlanesRegion`)**:
  - **Cos'è una `G4Region` (`SiPlanesRegion`)**: è un'etichetta che raggruppa solo i 3 piani di Silicio (`DetectorConstruction.cc`) per applicarvi regole fisiche locali diverse dal resto del World. Nell'aria esterna resta il taglio standard largo (`700 µm`) per mantenere veloce la simulazione, mentre dentro i 3 piani sottili si usa un taglio fine di **`10 µm`**.
  - **Cos'è il *production cut* (in distanza, non in energia)**: in Geant4 il taglio di produzione è una **distanza minima (*range cut*)** che una particella secondaria (elettrone secondario / raggio $\delta$, `e+`, `gamma`) deve poter percorrere per essere creata come traccia indipendente. Sotto il cut l'energia viene depositata localmente sul posto (perdita continua + fluttuazioni); sopra il cut la particella secondaria viene emessa e tracciata passo dopo passo.
  - **Come `10 µm` porta alla soglia di `~31.8 keV` per i raggi $\delta$**: Geant4 converte automaticamente la distanza in energia per ogni materiale usando il potere frenante; nel Silicio ($\rho = 2.33\text{ g/cm}^3$) un elettrone con *range* di `10 µm` ha proprio energia cinetica **`~31.8 keV`** (mentre il limite minimo globale della tabella è abbassato da `990 eV` a `250 eV` per non troncare i fotoni molli).
  - **Perché è essenziale per la coda di Landau**: con il cut di default (`700 µm`, cioè `~450 keV` nel Silicio) Geant4 non creerebbe quasi nessun raggio $\delta$ e scaricherebbe localmente anche secondari da `100–200 keV` che in realtà fuggono da un piano sottile da `200 µm`. Con `10 µm` (`1/20` dello spessore del piano), invece, i raggi $\delta$ sotto `31.8 keV` restano confinati nel piano mentre quelli energetici (`≥ 31.8 keV`) vengono tracciati esplicitamente e possono uscirne, riproducendo correttamente la coda alta di Landau-Vavilov.
  - *Frase pronta per la relazione:* «I 3 piani di Silicio sono stati inseriti in una `G4Region` dedicata (`SiPlanesRegion`) con un *production cut* ridotto a `10 µm` (corrispondente a `~31.8 keV` per i raggi $\delta$ nel Silicio), molto inferiore allo spessore del rivelatore (`200 µm`). In questo modo gli elettroni secondari energetici vengono tracciati esplicitamente e possono sfuggire dal piano, riproducendo correttamente la coda di Landau-Vavilov senza rallentare il tracciamento nell'aria circostante.»

### Modellazione realistica della sorgente `90Sr/90Y` (`macros/run_sr90_highstat.mac` + `sim/src/StackingAction.cc`)
La catena reale è:
$$^{90}\text{Sr} \xrightarrow[\beta^-\;(E_{\max}=546\text{ keV})]{T_{1/2}=28.8\text{ anni}} {}^{90}\text{Y} \xrightarrow[\beta^-\;(E_{\max}=2.28\text{ MeV})]{T_{1/2}=64\text{ ore}} {}^{90}\text{Zr (stabile)}$$

Nella simulazione abbiamo dovuto gestire **due aspetti sottili** di Geant4:
1. **Separazione dei due decadimenti (equilibrio secolare senza pileup artificiale)**:
   - Di default, se in Geant4 si genera uno ione `90Sr`, Geant4 simula l'intera catena (`90Sr → 90Y → 90Zr`) **dentro lo stesso singolo evento**, sommando i depositi dei due beta come se arrivassero nello stesso istante (mentre in realtà passano in media 64 ore!).
   - Soluzione: in `run_sr90_highstat.mac` generiamo **50% `90Sr` e 50% `90Y`** (equilibrio secolare esatto) e in `StackingAction.cc` attiviamo `/sim/killDaughterY90 true`, che ferma lo ione figlio `90Y` prodotto dal `90Sr` prima che decada nello stesso evento. Così ogni evento contiene un solo decadimento beta reale.
2. **Filtro angolare a cono (`/sim/setDecayConeAngle 45 deg`)**:
   - Il decadimento radioattivo è isotropo in $4\pi$, ma il rivelatore `P1` (`20×20 mm²` a `20 mm`, sorgente di raggio `1 mm`) copre solo un angolo polare massimo di `~37.1°` agli spigoli (`~15%` della sfera nel cono a `45°`).
   - Per non sprecare l'85% del tempo di calcolo a tracciare elettroni emessi all'indietro o di lato, `StackingAction.cc` scarta **prima del primo step** i prodotti di decadimento emessi oltre `45°` rispetto all'asse $+z$.
   - Poiché `45° > 37.1°`, nessun elettrone diretto verso il telescopio viene toccato: la simulazione è **fisicamente identica al $4\pi$ completo** (senza pesi statistici), ma circa **7 volte più veloce** (`2.000.000` decadimenti in `56 s` su 4 thread!).

---

## 4. Mappa rapida del codice C++ (`sim/`)

Se devi spiegare l'architettura del codice Geant4, ogni classe ha un ruolo preciso:

- **`sim/src/main.cc`**: avvia Geant4 in modalità batch multithreaded (`G4RunManagerFactory`), registra geometria, fisica e azioni, ed esegue la macro `.mac` passata da riga di comando.
- **`sim/include/DetectorConfig.hh`**: unico file con le costanti geometriche e fisiche (`200 µm`, `20×20 mm²`, gap `0.4 mm` / passo `0.6 mm`, `10 µm` cut).
- **`sim/src/DetectorConstruction.cc`** (+ `DetectorMessenger.cc`): costruisce il World in aria, i 3 piani di Silicio (`copyNo = 0, 1, 2`) e la `SiPlanesRegion` con cut a `10 µm`.
- **`sim/src/PhysicsList.cc`**: registra `EmStandardPhysics_option4`, `DecayPhysics`, `RadioactiveDecayPhysics` e imposta i tagli di produzione (`250 eV` minimo).
- **`sim/src/PrimaryGeneratorAction.cc`**: usa `G4GeneralParticleSource` (GPS) per poter cambiare sorgente (MIP o `90Sr/90Y`) direttamente dalle macro `.mac` senza ricompilare.
- **`sim/src/StackingAction.cc`** (+ `StackingMessenger.cc`): implementa `/sim/killDaughterY90` e `/sim/setDecayConeAngle`.
- **`sim/src/SteppingAction.cc`**: a ogni passo di tracciamento controlla se la particella si trova dentro uno dei 3 piani di Silicio e somma l'energia depositata (`GetTotalEnergyDeposit()`) nel piano corrispondente (`copyNo = 0, 1, 2`).
- **`sim/src/EventAction.cc`**: azzera i 3 contatori a inizio evento; a fine evento scrive una riga nella ntupla **solo se almeno un piano ha `edep > 0`** (così il `.csv` resta leggero, `~2.8 MB` per 2 milioni di decadimenti).
- **`sim/src/RunAction.cc`** e **`ActionInitialization.cc`**: inizializzano i 4 worker thread e gestiscono apertura/scrittura/chiusura della ntupla `.csv` tramite `G4AnalysisManager`.

---

## 5. Come funziona lo script per la relazione (`analysis/report_plots.py`)

Lo script legge i 4 file generati dai 4 thread (`output/sr90_highstat_nt_edep_t0..3.csv`), li concatena in un'unica tabella di `117.923` eventi non nulli e svolge 3 passaggi:

1. **Selezioni offline con soglia `thr = 10 keV`**:
   - `m12 = (p1 > 10) & (p2 > 10)` → `60.128` doppie coincidenze (usate per `Fig. 2` e `Fig. 3`).
   - `m_ideal = (p1 > 10) & (p3 > 10) & (p2 > 0)` → `41.227` eventi ideali con trigger su `P1` e `P3` e nessuna soglia su `P2` (usati in `Fig. 3`).
   - `m123 = (p1 > 10) & (p2 > 10) & (p3 > 10)` → `41.226` triple coincidenze (usate in `Fig. 1` per confrontare `P1`, `P1+P2`, `P1+P2+P3` sugli stessi elettroni).
2. **Fit Langaus (Landau $\otimes$ Gaussiana)**:
   - Calcola numericamente la convoluzione tra la distribuzione di Landau esatta (`scipy.stats.landau`) e una Gaussiana, fittando l'istogramma con `scipy.optimize.curve_fit` (pesi poissoniani $\sqrt{N_i}$).
   - *Perché Langaus e non Landau pura*: nei rivelatori sottili al Silicio gli elettroni atomici sono legati nelle shell (effetto Bichsel) e in laboratorio c'è rumore elettronico gaussiano; entrambi introducono un allargamento gaussiano che la Landau pura non descrive. La Langaus include la Landau pura come caso limite ($\sigma_G \to 0$).
   - Dalla curva fittata estrae l'**MPV esatto** (ascissa del massimo della curva).
3. **Output salvati in `output/relazione/`** (sia `.png` a 300 dpi che `.pdf` vettoriale):
   - **`fig1_spessori_1_2_3_piani`**: validazione fisica della simulazione (`MPV`: `59.1 → 128.3 → 205.2 keV`, forma che si allarga e diventa più simmetrica da `200` a `600 µm`).
   - **`fig2_confronto_p1_vs_p2`**: confronto diretto del setup reale a 2 piani (`Piano 1: 62.1 keV` vs `Piano 2: 65.2 keV`).
   - **`fig3_confronto_ideale_3piani`**: confronto dei due casi a 2 piani con il riferimento ideale a 3 piani (`62.6 keV`), che dimostra visivamente come in laboratorio la misura sul **Piano 1** si sovrapponga quasi perfettamente al caso ideale.
   - **`fig4_confronto_p1_vs_ideale`**: confronto pulito tra la sola configurazione scelta in laboratorio (`Piano 1`, `62.1 keV`) e la situazione ideale a 3 piani (`Piano 2`, `62.6 keV`).
   - **`numeri_chiave.txt`**: riepilogo essenziale dei numeri da citare nel testo.

---

## 6. Mini-FAQ per rispondere ai compagni o al docente

- **«Perché nella simulazione ci sono comunque 3 piani se in laboratorio ne funzionano solo 2?»**
  Perché nel telescopio reale il terzo piano è fisicamente montato nel pacco (`0.4 mm` dietro `P2`), solo non letto/non funzionante: mantenerlo nella geometria Geant4 riproduce esattamente anche l'eventuale retrodiffusione (*backscattering*) da `P3` verso `P2`, e in più nello stesso run otteniamo gratis sia la verifica su `1/2/3` piani (`Fig. 1`) sia il riferimento ideale a 3 piani (`Fig. 3`).
- **«Il filtro del cono a `45°` non falsa i risultati?»**
  No: il primo piano (`20×20 mm²` a `20 mm` dalla sorgente) sottende un angolo massimo di `37.1°` agli spigoli. Gli elettroni emessi oltre `45°` mancherebbero comunque il rivelatore; scartarli subito riduce solo i tempi di calcolo senza introdurre bias né pesi.
- **«Perché in `Fig. 1` anche con 3 piani (`600 µm`) la curva è ancora un po' asimmetrica e non una Gaussiana perfetta?»**
  È esattamente ciò che prevede la fisica (regime di Vavilov): per `200 µm` siamo in pieno regime di Landau; salendo a `400` e `600 µm` l'asimmetria diminuisce progressivamente (si vede la curva che si avvicina alla simmetria), ma per raggiungere una Gaussiana quasi pura per elettroni relativistici servono spessori dell'ordine di diversi millimetri di Silicio.
- **«Perché l'MPV con la sorgente `90Sr/90Y` (`~59–62 keV`) è più alto del MIP perpendicolare da `2.28 MeV` (`52.1 keV`)?»**
  Per due motivi fisici che si sommano: (1) lo spettro del `90Y` è continuo, quindi molti elettroni hanno energie tra `0.4` e `1.2 MeV` dove $\beta < 1$ e $\text{d}E/\text{d}x$ è leggermente sopra il minimo di ionizzazione; (2) con piani da `2 × 2 cm²` a `2 cm` dalla sorgente e gap `0.4 mm`, gli elettroni incidono anche con angoli obliqui fino a `~37°`, allungando il cammino medio nel Silicio ($d/\cos\theta > 200\text{ µm}$).
- **«Come si giustifica la scelta della soglia di `10 keV`?»**
  Su tre argomenti fisici verificati direttamente dalla simulazione:
  1. **Sopra il rumore elettronico e i depositi spuri**: nei rivelatori al Silicio da banco una soglia intorno a `10 keV` serve a modellare un discriminatore realistico che rigetta il rumore elettronico di piedistallo (tipicamente $\sigma_{\text{noise}} \sim 2–3\text{ keV}$, quindi `10 keV` $\approx 3–5\sigma$) e i depositi di bassissima energia (fotoni X molli / secondari di bordo) che non farebbero scattare il trigger.
  2. **Molto al di sotto del bordo sinistro della curva di Landau**: in `200 µm` di Silicio il fronte di salita della Landau di un elettrone passante inizia attorno a `~35–40 keV` (con `MPV ≈ 62 keV`). Una soglia di `10 keV` è quindi **~4 volte inferiore** all'inizio del segnale fisico e garantisce di non tagliare né deformare la coda sinistra della distribuzione.
  3. **Insensibilità verificata (ampio plateau di stabilità)**: variando la soglia offline tra **`5 keV` e `35 keV`**, l'MPV misurato sul Piano 1 rimane invariato entro **`< 0.1 keV`** (`62.15 → 62.08 keV`, variazione `< 0.15%`, con `FWHM` costante a `39.6 keV`). Quindi `10 keV` non è un parametro critico, ma un punto rappresentativo all'interno di un ampio plateau fisico in cui il risultato è del tutto stabile.

  *Frase pronta per la relazione:* «Per selezionare le coincidenze tra i piani è stata applicata offline una soglia energetica di `10 keV`, sufficientemente alta da sopprimere depositi spuri di bassissima energia e rumore di piedistallo ma molto inferiore al fronte di salita della distribuzione di Landau in `200 µm` di Silicio (`~35–40 keV`). Si è inoltre verificato che variando la soglia nell'intervallo `5–35 keV` l'MPV e la FWHM rimangono stabili entro `< 0.2%`.»
- **«Perché misurando sul Piano 2 compaiono eventi anche nella coda BASSA (`10–35 keV`), e come mai la differenza rispetto al Piano 1 è così evidente anche se in prima approssimazione potrebbero sembrare indifferenti?»**
  1. **Origine fisica degli eventi nella coda bassa (`10–35 keV`) su `P2`**: un elettrone di energia intermedia dello spettro $\beta^-$ (es. `~270 keV`) riesce ad attraversare l'intero primo piano `P1` perdendo quasi tutta la sua energia cinetica (`~250 keV`) ed emerge da `P1` con soli **`10–35 keV` residui**. Entrando in `P2`, percorre pochi micron e **si arresta completamente**, depositando esattamente quei `10–35 keV` — cioè *meno* del minimo depositato da un elettrone che attraversa tutti i `200 µm` di Silicio (`~35–40 keV`).
     - Nella nostra simulazione Geant4 (`60.128` doppie coincidenze `P1 & P2`), gli eventi con `10 < edep_p2 < 35 keV` sono **`1.116` (`1.86%`)**: di questi, il **`99.8%` (`1.114`) ha `edep_p3 = 0`** (si sono fermati in `P2`) e la loro mediana di energia depositata in `P1` è proprio **`249.3 keV`**.
     - Al contrario, in `P1` un elettrone che accende `P2` ha *dovuto* attraversare tutti i `200 µm` di `P1`, quindi non può quasi mai depositare `10–35 keV` (infatti in `P1` ci sono appena `7` eventi su `60.128`, lo `0.01%`).
     - In breve, gli elettroni che si fermano in `P2` popolano **entrambe** le code di `P2`: quelli che escono da `P1` quasi scarichi (`10–35 keV`) creano il gradino nella **coda bassa**, mentre quelli che escono con `80–250 keV` residui (range $< 200\text{ µm}$) si fermano comunque dentro `P2` e gonfiano la **coda alta**.
  2. **Perché la differenza è così marcata (quando invece sarebbe "indifferente")**:
     - L'equivalenza tra `P1` e `P2` vale in ottima approssimazione per **particelle MIP pure ad alta energia** (es. raggi cosmici o `e-` monoenergetici da `2.28 MeV`), dove praticamente nessuna particella si ferma in `P2` e lo scattering multiplo in `P1` è contenuto.
     - Con una sorgente $\beta^-$ continua come $^{90}\text{Sr}/^{90}\text{Y}$ e una geometria molto compatta (`2 × 2 cm²`, gap `0.4 mm`), invece, una frazione importante di elettroni ha energia compresa tra `~220` e `~500 keV` (attraversa `P1` ma non `P2`) e subisce forte scattering multiplo in `P1` entrando comunque in `P2` ad angoli obliqui grazie al gap strettissimo di `0.4 mm`. Per questo misurare su `P2` sposta l'MPV (`62.1 → 65.2 keV`, `+4.1%` rispetto all'ideale) e allarga la `FWHM` del `+32%` (`39.6 → 52.4 keV`), mentre misurare su `P1` riproduce la configurazione ideale a 3 piani entro `-0.7%` (con `FWHM` pressoché identica: `39.6` vs `39.7 keV`).
- **«Se in laboratorio la soglia del discriminatore è più alta (`30–40 keV`), chi misura sul Piano 2 vede comunque differenze rispetto al Piano 1?»**
  Sì: alzando la soglia a `30–40 keV` il gradino a bassa energia (`10–35 keV`) su `P2` viene tagliato via e non si osserva più, **ma il picco spostato a destra, la maggiore larghezza e la coda alta rimangono intatti**, perché gli elettroni che si arrestano in `P2` con `80–250 keV` residui e quelli a cammino obliquo depositano energie ben sopra la soglia. Anche con soglia `35 keV` e rumore `σ = 5 keV`, la simulazione mostra su `P2` un `MPV` più alto (`65.6` vs `62.1 keV`, `+5.6%`), una `FWHM` del **`+30%` più larga** (`57.7` vs `44.4 keV`) e una coda alta molto più popolata (`P90 ≈ 296` vs `234 keV`).
- **«In coincidenza `P1 & P2` misuriamo solo elettroni dell'Ittrio (`90Y`) o anche dello Stronzio (`90Sr`)?»**
  In maggioranza dell'Ittrio, ma **non il 100%**: gran parte dei beta dello $^{90}\text{Sr}$ ($Q = 546\text{ keV}$) ha energia `< 213 keV` e si ferma in `P1`, ma la coda più energetica (`~220–546 keV`) riesce comunque ad attraversare `P1` e far scattare `P2`. Negli eventi in coincidenza `P1 & P2` resta quindi circa un **`~20–25%` di $^{90}\text{Sr}$** accanto al **`~75–80%` di $^{90}\text{Y}$** (in accordo con il fit sperimentale). Per questo è importante simulare entrambi gli isotopi e non solo $^{90}\text{Y}$.
- **«Perché abbiamo messo `50% 90Sr + 50% 90Y` + `/sim/killDaughterY90 true` per evitare il pileup? In laboratorio il pileup non c'è comunque?»**
  Esatto: in laboratorio il pileup tra padre e figlio **non esiste**, ed è proprio per *evitare un pileup finto di Geant4* che abbiamo usato questo accorgimento:
  - **Nella realtà (equilibrio secolare)**: ogni secondo decadono 50% nuclei di $^{90}\text{Sr}$ e 50% di $^{90}\text{Y}$, ma un nucleo figlio $^{90}\text{Y}$ decade in media **64 ore dopo** il padre $^{90}\text{Sr}$. Nella finestra temporale del rivelatore (pochi microsecondi) arriva quindi **sempre un elettrone solo** (o da $^{90}\text{Sr}$ o da $^{90}\text{Y}$).
  - **In Geant4 di default (`100% 90Sr` senza filtro)**: un singolo `event_id` segue tutta la catena fino al nucleo stabile senza tener conto delle 64 ore di attesa, quindi nello **stesso evento** sommerebbe i depositi di **due elettroni insieme** ($^{90}\text{Sr}$ a $t = 0$ + $^{90}\text{Y}$ a $t = 64\text{ h}$: pileup artificiale!).
  - **Con `50% 90Sr + 50% 90Y` e `killDaughterY90 true`**: nel 50% degli eventi parte un $^{90}\text{Sr}$ e il figlio $^{90}\text{Y}$ viene fermato (1 elettrone solo); nell'altro 50% parte un $^{90}\text{Y}$ che decade in $^{90}\text{Zr}$ stabile (1 elettrone solo). Si riproduce così esattamente l'equilibrio secolare reale `50/50` con zero pileup artificiale, lasciando poi ai `200 µm` di Silicio il compito di attenuare naturalmente lo $^{90}\text{Sr}$.
- **«Cosa significa esattamente "50% $^{90}\text{Sr}$ e 50% $^{90}\text{Y}$ in equilibrio secolare"? E cosa elimina davvero misurare su `P1` rispetto a `P2`?»**
  - **Equilibrio secolare (`50% / 50%` di *attività*, non di numero di atomi)**: poiché il padre $^{90}\text{Sr}$ ($T_{1/2} = 28.8\text{ anni}$) vive molto più a lungo del figlio $^{90}\text{Y}$ ($T_{1/2} = 64\text{ ore}$), dopo qualche settimana si raggiunge uno stato stazionario in cui ogni secondo decadono tanti nuclei di $^{90}\text{Y}$ quanti ne vengono prodotti dal $^{90}\text{Sr}$: $A(^{90}\text{Sr}) = A(^{90}\text{Y})$, ossia $\lambda_{\text{Sr}} N_{\text{Sr}} = \lambda_{\text{Y}} N_{\text{Y}}$. Quindi metà degli elettroni emessi al secondo proviene da $^{90}\text{Sr}$ e metà da $^{90}\text{Y}$ (sempre uno alla volta, mai in coppia).
  - **Cosa cambia tra `P1` e `P2` sulla coda alta**: su `P1` la coda alta *intrinseca* della curva di Landau (dovuta agli urti rari ad alto trasferimento / raggi $\delta$) resta ovviamente presente, così come gli elettroni lenti che attraversano appena `P1`; ciò che si evita misurando su `P1` invece che su `P2` sono le **tre distorsioni aggiuntive** tipiche di `P2`: (1) gli elettroni che **si arrestano dentro `P2`** (coda bassa se arrivano con `10–35 keV`, coda alta se arrivano con `80–250 keV`), (2) il **rallentamento in `P1`** (elettroni più lenti → $\text{d}E/\text{d}x \propto 1/\beta^2$ più alto) e (3) lo **scattering multiplo in `P1`** (incidenza più obliqua → cammino effettivo $d/\cos\theta > 200\text{ µm}$).
