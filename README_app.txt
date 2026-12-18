火眼金睛 (Huo Yan Jin Jing) - Windows application
===================================================
"Fiery eyes, golden pupils": Sun Wukong's true sight, which sees through every
disguise. This program does the same for partial discharge - it picks the true PD
out of the noise.

THIS VERSION: DETECTION ONLY. It extracts the PD pulses and leaves every phase
exactly as recorded - no frequency reconstruction (Ti), no sync-lock check, no
phase rebuild and no phase shift. The sync-frequency field is not changed.

No Python or installation needed. Copy this folder anywhere (e.g. C:\HuoYanJinJing)
and double-click 火眼金睛.exe.

USING IT
  1. Incoming folder 1 - where new .pd2 files arrive.
     Output folder 1   - where its output files go.
  2. Optional second pair: Incoming folder 2 -> Output folder 2. Leave both empty
     to watch only folder 1. Files from incoming folder 1 always go to output
     folder 1, and files from incoming folder 2 to output folder 2.
     All four folders must be different.
  3. Press "Start watching". Each new .pd2 file is processed once it has finished
     copying; progress shows in the window, with lines marked [1] or [2] for the
     pair. Files already in the incoming folders are processed too. The incoming
     folders are never modified.
  4. "Stop" pauses watching. Files already processed are not done again.
     "Open output 1" / "Open output 2" open the output folders.

  The folders and options are remembered. Tick "Start watching when opened" and
  put a shortcut to 火眼金睛.exe in the Startup folder (Win+R, type
  shell:startup) to have it watch automatically after every log-in.

OUTPUT (per input file)
  <name>_PD_extracted.pd2     PD pulses only, phase as recorded
  <name>_positive_pair.pd2    positive PD + their negative counterpart 180 deg away
  <name>_negative_pair.pd2    negative PD + their positive counterpart 180 deg away
                              (the opposite polarity; see POLARITY PAIRS)
  <name>_analysis.png         PRPD of the PD (halves A/B marked, negative pair
                              drawn hollow), extracted waveforms
  Each output folder gets its own:
  rectifier_log.csv           one line per file: PD counts, how they were found,
                              cluster phases, pair counts, notes
  rectifier.log               running log, including any errors

POLARITY PAIRS
  Each PD keeps the polarity it shows on the PRPD (sign of its largest sample).
  The cycle is split into two halves 180 deg apart:
    half A - centred on the main positive cluster (where positive PD are densest)
    half B - the other half
  Every PD of <name>_PD_extracted.pd2 goes into exactly one of two files:
    <name>_positive_pair.pd2   positive PD in half A + negative PD in half B
                               = the positive pulses and their negative
                                 counterpart 180 deg away
    <name>_negative_pair.pd2   negative PD in half A + positive PD in half B
                               = the opposite polarity: negative pulses at the
                                 phase of the positive cluster, and their
                                 positive counterpart 180 deg away
  A file with no pulses is not written. The log window, rectifier.log and
  rectifier_log.csv give half A's range and how many PD went into each file.
  Phases are never shifted: in PDProcessing, set the phase shift to 0 to see the
  angles given in the log (any shift you set moves both halves together).
  All phases are exactly as recorded in the incoming file.
  <name>_opposite_polarity.pd2 from earlier versions is removed when its file
  is processed again.

PD RECOGNITION
  File names and numbers do not matter. 25 reference waveforms are built in
  (folder "references"; the same waveform under two names is used once):
    B1_083 (gis_B1_waveform)
    LN75MVA TF1  GIS B1/B2/B3 and TF B1/B2/B3, two of each (__1, __2)
    LN75MVA TF2  GIS Y1/Y2 and TF Y1/Y2, two of each
    TampsAve10 TF4  GIS B1, GIS B3, TF B1, TF B2, TF B3
  (the earlier TF_B1/TF_B2/TF_B3 are the same as LN75MVA TF1 TF B1/B2/B3 __1).
  They cover both families seen so far: second spike about 1.2 us after the
  first (LN75MVA TF1, B1_083) and about 0.5 us after it (LN75MVA TF2,
  TampsAve10), with the second spike upright or inverted.
  A pulse, upright or inverted (either polarity), counts as PD when EITHER test
  passes:

  A) Spike pair - the emphasis, open to variations of the second spike:
    - its FIRST SHARP SPIKE has the shape of one of the reference spikes,
      clearly above the noise, and
    - it is followed by a SMALLER sharp SPIKE of EITHER polarity (no taller than
      the main spike) that stands out: taller than anything between it and the
      main spike and than anything in the 1 us after it - at ANY distance of
      0.3 us or more after the main spike (no upper limit; the references have
      about 0.5 us and 1.2 us), and
    - apart from that second spike, the main spike settles instead of ringing on
      (continuous ringing = interference). On a noisy background the settling
      is judged against the pre-trigger noise, for clear spike pairs only.
  B) Reference match - the 0.8-3.2 us waveform matches one of the reference
     waveforms (correlation >= 0.70, upright or inverted).

  The log reports how many PD each test found and the typical distance between
  the two spikes. To add reference waveforms, put their .txt files (500 samples at
  10 ns, two columns: time and amplitude) in a folder and choose it as "Extra
  references" in the window.

PHASE
  - No phase correction of any kind: every pulse keeps the phase recorded in the
    incoming file, and the sync-frequency field is left as it is.
  - Waveforms and time stamps are unchanged; every output is read back and checked.
  - Files processed by an older version are redone automatically by this one.

FIRST START
  - Windows SmartScreen may say "Windows protected your PC" because the program is
    not code-signed: click "More info" -> "Run anyway". Company antivirus may need
    IT to allow it.
  - Start-up takes a few seconds while the program unpacks itself.

COMMAND LINE (optional, no window)
  火眼金睛.exe --watch C:\in --out C:\out [--watch2 C:\in2 --out2 C:\out2]
                   [--once] [--refs C:\my_references] [--no-figures]
