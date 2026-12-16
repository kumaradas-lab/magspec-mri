# Sequential T1/T2 and Temperature Acquistion & Contrast Analysis (Using 0.5T MagSpec BenchTop MRI)

**By:** Mohit Singh Aulakh  
**Supervisor:** Dr. Carl Kumaradas  
**Hardware:** 
1. 0.5T MagSpec Benchtop MRI (By Pure Devices) 
2. Osensa Temperature Probe  
3. 5.0 mm NMR test tubes

## Summary & Purpose
I created the code (Sequential_T1_T2_Experiment.m and +mri_relaxometry) to run timed sequential T1 and T2 measurements using the 0.5T MagSpec benchtop MRI. Unlike the demo codes provided, this code runs continously and can acquire both T1 and T2 sequentially rather then one at a time, and without live GUI popups (which can lag or crash during long loops and don't export clean CSV data). The data acquired each run is exported to CSV files. 

In my study, I am testing nanoparticles with a magnetic core and a gold shell (placed in the bottom 1 cm of a 5.0 mm diameter test tube) while heating them with a laser. As heating changes T1 and T2 over time, the code lets me continuously measure T1, T2, and temperature (using Osensa and/or MRI phase shift) for a set run time, export the data to CSV, and then compare it against a clean water baseline. The overall goal is to figure out which gold-shell to magnetic-core ratio and concentration gives the fastest laser heating and the strongest T1 and/or T2 contrast against water across different temperatures.

---

## How to Run

1. **Start-of-Day Manual Shim (Once Per Session):**
   - Before running your first scan of the day, manually shim the magnet (`Demo_Auto_ParameterSearch` / `Find_Shim`) using the **10 mm oil reference sample**.
   - Do **not** shim on magnetic nanoparticle samples (their short $T_2^*$ can degrade the shim or cause it to fail).

2. **Run Acquisition:**
   In matlab run Sequential_T1_T2_Experiment.m
   - Press `1` to run with your last saved defaults, or `2` to change settingsand optional sample metadata (`SampleID`, `Core_nm`, `Shell_nm`, `Conc_mg_mL`, `Conc_Fe_mM`, `ExpPhase`) (press Enter on any question to keep its current value).
   - Run a **Water** baseline tube first, then swap in the **Nanoparticle** tube.
   - To save directly to Google Drive instead of the local `output/` folder, uncomment `cfg.BaseOutputDir` in `Sequential_T1_T2_Experiment.m`.

3. **Run Contrast Analysis:**
   In matlab run Contrast_Analysis.m
   - Select your clean water baseline file first, then your nanoparticle sample file.
   - Choose how to match the water baseline to your sample:
     1. **Constant average** - best for constant room-temperature runs.
     2. **Match by Temperature** - interpolates water $R_1(T)$ and $R_2(T)$ at each sample temperature (best for cooling/heating runs).
     3. **Match by Time** - interpolates water $R_1(t)$ and $R_2(t)$ at each sample timestamp.

---

## Folder Name & File Breakdown (`Seq T1-T2 Acq and Cont with Temp/`)

- `Sequential_T1_T2_Experiment.m` - Main script ran at start to begin a timed experiment. Loads saved defaults (press `1` to run, `2` to edit and save new defaults) and starts the loop.
- `Contrast_Analysis.m` - Separate script used after a clean water and nanoparticle data acquisiton. Using the clean water file and a nanoparticle sample file (.csv or .mat) the T1/T2 contrast, relaxation rate changes, and heating rate can be computed.
- `saved_defaults.json` - Automatically created when settings at startup are edited, so choices stay saved as the new defaults for the next run.

- `+mri_relaxometry/` - MATLAB package folder holding the 6 classes:
  - `ExperimentConfig.m` - Keeps all experiment settings, sample starting estimates (water vs. nanoparticles), optional sample metadata (SampleID, Core_nm, Shell_nm, Conc_mg_mL, Conc_Fe_mM, ExpPhase), start-of-day oil-shim reminder, startup menu, JSON default save/load, and input checks.
  - `MagSpecHardware.m` - Runs `LoadSystem()` once, checks magnet Larmor frequency drift (`Find_Frequency_Sweep`), and safely connects/disconnects the Osensa COM port.
  - `RelaxometrySequences.m` - Builds and runs the actual MagSpec pulse sequences (2D T1, 2D T2, 0D T1, 0D T2, and optional 2D FLASH). All 2D scans share `configure2DSlice` so the T1, T2, and FLASH maps always line up pixel-for-pixel at the same spot in the tube.
  - `RelaxationAnalyzer.m` - Isolates the narrow 0.5 mm tube pixels (without erasing them like the default MagSpec 3x3 erosion does), fits T1/T2 using `fit_exp`, calculates goodness-of-fit R^2(computeFitR2) for 2D and 0D fits,builds `M0` intensity maps, and picks valid `TurboFactor` divisors.
  - `ExperimentLogger.m` - Makes dated output folders (`yyyy-MM-dd`) with auto-incrementing run numbers (`run01`, `run02`, ...), saves the CSV after every cycle so partial runs aren't lost, (including fit std, fit R^2, fLarmor_Hz, 3-point Osensa temps, unwrapped DeltaT_MRI_C, and sample metadata), saves the .mat backup, and plots the summary figure at the end.
  - `SequentialExperimentRunner.m` - Ties all the classes together in the timed `T1 -> T2 (-> FLASH)` loop, takes 3 Osensa readings per cycle (Start, Mid, End), locks HW.fLarmor during FLASH PRF runs, and auto-updates the T1/T2 estimates between cycles as the sample heats up.

---
Note: All of the explanations are in reference to a 5.0 mm NMR test tube
---
Note: Alot of the code simplify adapts the code in demo files
---

## Acquisition Modes Explained (What Each One Does & When to Use It)

- **2D Fast (`2D_Fast`) — 2D Spatial T1 & T2 Mapping**
 - *Purpose* Takes a 5 mm thick horizontal slice (`zx` plane, perpendicular to the vertical tube) using Turbo Spin Echo / RARE, fits T1 and T2 at every pixel inside the 0.5 mm tube, and saves both the average and the 2D maps.
 - *Use Case* Normal runs where the actual tube cross-section needs to be seen, check if heating or nanoparticles are uniform across the tube, and compare exact pixel-for-pixel T1/T2 maps.
 - *Larmor Frequency Lock:* When FLASH thermometry is ON, `HW.fLarmor` is swept once at startup and then **locked** for the entire run (matching `MR_Therm.m`). Re-sweeping mid-run would shift the receiver frequency and cause large artificial phase jumps (or cancel out the real water PRF shift). When FLASH is OFF, periodic frequency sweeps still run every 120 s to track magnet drift.

- **0D Fast (`0D_Fast`) — Bulk Relaxometry (Inversion Snapshot + CPMG)**
  - *Purpose* Turns off imaging gradients and measures the entire sample inside the RF coil as one single bulk T1 and bulk T2 (~5-20 s per cycle).
  - *Use Case* High nanoparticle concentrations or thick magnetic cores where T2 drops very short (< 3 ms, too fast for 2D imaging gradients), or whenever the maximum SNR is needed and the fastest possible cycles.

- **Slice vs. Voxel Output (`SpatialMode`: `'slice'` vs. `'voxel'`)**
  - *`'slice'`* logs 1 averaged `(Time_s, T1_s, T2_s)` row per cycle to the main CSV. Best for clean, quick comparison plots.
  - *`'voxel'`* keeps the main summary CSV **and** writes a second `_voxels.csv` file listing every ROI pixel's own `(Cycle, Time_s, VoxelRow, VoxelCol, T1_s, T2_s, T1_M0, T2_M0)`. Best when looking at individual pixels (like hot spots during laser heating) or compute voxel-by-voxel contrast. Long Acquistion time, temperature might change between acquisiton of one voxel to another. 

- **2D FLASH Phase-Shift Thermometry (`UseFlashThermometry = true`)**
  - *Purpose* Adds a short (~2 s) 2D gradient-echo FLASH scan right after T1 and T2 on the exact same slice. Because Spin Echo 180-degree pulses cancel out static phase shifts, FLASH is needed to keep the temperature-dependent PRF phase shift (`DeltaPhase_rad`) and convert it to `DeltaT_MRI_C`.
  - *Use Case* Laser-heating runs where MRI phase-shift temperature needs to be tracked alongside T1, T2, and the Osensa probe in the same experiment.

---

## Program Flow Diagrams (Keyboard ASCII)

### 1. Main Acquisition Loop (`Sequential_T1_T2_Experiment.m`)

```text
  [Start: Sequential_T1_T2_Experiment.m]
                    |
  +-------------------------------------+
  | ExperimentConfig()                  |
  | - Loads saved_defaults.json         |
  | - Prints current saved defaults     |
  +-------------------------------------+
                    |
        < Use saved defaults? >
        |                     |
        |                     |
      [1: Yes]            [2: No]
        |                     |
        |                     |
        |       +---------------------------+
        |       | Prompt settings 1-by-1    |
        |       | (Enter = keep current)    |
        |       | Save saved_defaults.json  |
        |       +---------------------------+
        |                     |
        |                     |
  +-------------------------------------+
  | Startup Hardware & Logger           |
  | - Validate settings                 |
  | - LoadSystem() once + Freq Sweep    |
  | - Connect Osensa (if enabled)       |
  | - Create output/yyyy-MM-dd/ folder  |
  +-------------------------------------+
                    |
  +------------- TIMED LOOP (while elapsed < TotalDuration_s)--------------+
  |                                                                        |
  |  [1. Freq Sweep] ---> every 120 s if FLASH OFF (LOCKED if FLASH ON)    |
  |         |                                                              |
  |  [2. Osensa Start] -> reads OsensaTemp_Start_C before T1               |
  |         |                                                              |
  |  [3. T1 Scan] ------> 2D RARE map (2D_Fast) or 0D Snapshot (0D_Fast)   |
  |         |             + computes T1_R2 fit quality                     |
  |  [4. Osensa Mid] ---> reads OsensaTemp_Mid_C between T1 and T2         |
  |         |                                                              |
  |  [5. T2 Scan] ------> 2D TSE map  (2D_Fast) or 0D CPMG (0D_Fast)       |
  |         |             + computes T2_R2 fit quality                     |
  |  [6. FLASH Scan] ---> (opt: 2D FLASH phase -> unwrap -> DeltaT_MRI_C)  |
  |         |                                                              |
  |  [7. Osensa End] ---> reads OsensaTemp_End_C + mean & dT_scan          |
  |         |                                                              |
  |  [8. Save Cycle] ---> updates .csv (+ _voxels.csv if voxel mode)       |
  |         |                                                              |
  |  [9. Auto-Update] --> updates T1/T2 est for next cycle as T changes    |
  |                                                                        |
  +------------------------------------------------------------------------+
                    | (Timer done)
  +-------------------------------------+
  | Final Save & Cleanup                |
  | - Final .csv & .mat backup saved    |
  | - Plot & save summary.png           |
  | - Auto-close Osensa COM port        |
  +-------------------------------------+
```

### 2. Contrast Analysis (`Contrast_Analysis.m`)

```text
  [Run Contrast_Analysis.m]
              |
  [Pick Water Baseline File (.csv or .mat)]
              |
  [Pick Nanoparticle Sample File (.csv or .mat)]
              |
  +---------------------------------------------+
  | Choose Water Baseline Matching Mode         |
  |  - Constant average (room temp)             |
  |  - Match by Temperature: Water R1(T),R2(T)  |
  |  - Match by Time: Water R1(t), R2(t)        |
  +---------------------------------------------+
              |
  +---------------------------------------------+
  | Compute Rates & Contrast vs. Water          |
  | - R1 = 1/T1,  R2 = 1/T2                     |
  | - Delta R1 = R1_sample - R1_water           |
  | - Delta R2 = R2_sample - R2_water           |
  | - Ratio    = Delta R2 / Delta R1 (= r2/r1)  |
  | - % T1 & T2 Contrast + Heating Rate (C/min) |
  +---------------------------------------------+
              |
  [Save <sample>_contrast.csv & 2x2 _contrast.png]
```


### Equations Used in `Contrast_Analysis.m` (and Reasoning)

1. **Relaxation Rates ($R_1$ and $R_2$):**
   $$R_1 = \frac{1}{T_1}, \qquad R_2 = \frac{1}{T_2} \qquad (\text{in }\text{s}^{-1})$$
   *Reasoning:* Relaxation times ($T_1$, $T_2$) do not add linearly when you add nanoparticles to water, but relaxation rates do:
   $$R_1 = R_{1,\text{water}} + r_1 C, \qquad R_2 = R_{2,\text{water}} + r_2 C$$
   where $C$ is the nanoparticle concentration and $r_1, r_2$ are the relaxivities.

  *Temperature-Matched Baseline Note:* Because clean water's $T_1(T)$ and $T_2(T)$ nearly double between $20^\circ\text{C}$ and $50^\circ\text{C}$, `Contrast_Analysis.m` optionally interpolate $R_{1,\text{water}}(T)$ and $R_{2,\text{water}}(T)$ at each sample cycle's temperature (or match by time) instead of subtracting one fixed room-temperature average.

2. **Relaxation Rate Enhancement vs. Water ($\Delta R_1$ and $\Delta R_2$):**
   $$\Delta R_1 = R_{1,\text{sample}} - R_{1,\text{water}} = r_1 C, \qquad \Delta R_2 = R_{2,\text{sample}} - R_{2,\text{water}} = r_2 C$$
   *Reasoning:* Subtracting the clean water baseline removes the background water signal so only the nanoparticle effect is left. $\Delta R_1$ and $\Delta R_2$ scale linearly with concentration $C$ and show the true strength of the nanoparticles (for example, dropping $T_2$ from 200 ms to 20 ms is 10x stronger than 2000 ms to 200 ms, even though both are a 90% drop). Higher $\Delta R_1$ means stronger T1 (bright) contrast; higher $\Delta R_2$ means stronger T2 (dark) contrast.

3. **Contrast Ratio ($\Delta R_2 / \Delta R_1$):**
   $$\frac{\Delta R_2}{\Delta R_1} = \frac{r_2 C}{r_1 C} = \frac{r_2}{r_1}$$
   *Reasoning:* Concentration $C$ cancels out, so this ratio lets me compare different gold-shell / magnetic-core thickness ratios directly even across different concentrations:
   - Low ($\approx 1\text{-}2$): favors **T1 (Bright)** contrast
   - High ($> 10$): favors **T2 (Dark)** contrast
   - Middle ($2\text{-}10$): **Dual-Mode T1/T2** contrast

4. **Percent T1 & T2 Contrast vs. Water:**
   $$\text{T1 Contrast (\%)} = 100 \times \frac{T_{1,\text{water}} - T_{1,\text{sample}}}{T_{1,\text{water}}}, \qquad \text{T2 Contrast (\%)} = 100 \times \frac{T_{2,\text{water}} - T_{2,\text{sample}}}{T_{2,\text{water}}}$$
   *Reasoning:* Gives an intuitive percentage showing how much the nanoparticles shorten $T_1$ and $T_2$ compared to clean water.

5. **Laser Heating Rate & MRI Phase-Shift Temperature (when enabled):**
   $$\text{Heating Rate} = \frac{T_{\text{end}} - T_{\text{start}}}{\Delta t_{\text{min}}} \quad (^\circ\text{C/min}), \qquad \Delta T_{\text{MRI}} = \frac{\Delta \phi}{\gamma \, \alpha \, B_0 \, \text{TE}}$$
   *Reasoning:* Tracks how fast each shell/core ratio heats under the laser (using Osensa temperature or the 2D FLASH proton resonance frequency phase shift $\Delta\phi$, where $\alpha = -0.010\text{ ppm/}^\circ\text{C}$ for water) so I can see how T1 and T2 contrast behave at higher temperatures.
---

## Main CSV Output Columns

- **Core Relaxometry:** `Time_s`, `T1_s`, `T2_s`
- **Fit Quality & Stability:** `T1_std_s`, `T2_std_s` (spatial std across ROI pixels; `NaN` in 0D mode), `T1_R2`, `T2_R2` (exponential fit $R^2$, close to `1` = clean fit), `fLarmor_Hz` (exact Larmor frequency used that cycle)
- **Osensa Probe (when `UseOsensa = true`):** `Temperature_C` (mean of the 3 reads), `OsensaTemp_Start_C` (before T1), `OsensaTemp_Mid_C` (between T1 & T2), `OsensaTemp_End_C` (after T2/FLASH), `OsensaDeltaT_Scan_C` (`End - Start` drift during that scan)
- **MRI PRF Thermometry (when `UseFlashThermometry = true`):** `DeltaPhase_rad`, `DeltaT_MRI_C`
- **Sample Metadata:** `SampleID`, `Core_nm`, `Shell_nm`, `Conc_mg_mL`, `Conc_Fe_mM`, `ExpPhase`

---

## Parts Taken from MagSpec Demo Code & Existing Lab Code

- **MagSpec / Pure Devices demos:** 
    1. Pulse sequence setup, slice rotation, phase correction, and exponential fitting are adapted from:
        * `Example_Spin_Echo_T1.m`
        * `Example_Spin_Echo_T2.m`
        * `Example_Turbo_Spin_Echo_T2_singleShot_for_Water.m`
        * `Demo_T1.m`
        * `Demo_T2.m`
        * `Localizer_Y_Height_Flash_2D.m`

    2. Pure Devices functions that are used:
        * `LoadSystem.m`
        * `ResetStructs.m`
        * `Find_Frequency_Sweep.m`
        * `sequence_Spin_Echo.m`
        * `sequence_Flash.m`
        * `sequence_Recovery.m`
        * `get_T2.m`
        * `fit_exp.m`

- **Scripts:** From `MR_Therm.m` and `enable_osensa.m` the following are used:
    * Osensa COM probe connection
    * dated folder + auto-incrementing run number naming
    * 2D FLASH PRF thermometry settings