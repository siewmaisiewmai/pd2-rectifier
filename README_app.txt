PD2 RECTIFIER - Windows application
===================================

No Python or installation needed. Copy this folder anywhere (e.g. C:\PD2Rectifier)
and double-click PD2Rectifier.exe.

USING IT
  1. Incoming folder - where new .pd2 files arrive.
  2. Output folder   - where the rectified files go (must be a different folder).
  3. Press "Start watching". Each new .pd2 file is processed once it has finished
     copying; progress shows in the window. Files already in the incoming folder
     are processed too. The incoming folder is never modified.
  4. "Stop" pauses watching. Files already processed are not done again.

  The folders and options are remembered. Tick "Start watching when opened" and
  put a shortcut to PD2Rectifier.exe in the Startup folder (Win+R, type
  shell:startup) to have it watch automatically after every log-in.

OUTPUT (per input file)
  <name>_PD_extracted.pd2     pulses matching the bay reference, corrected phase
  <name>_sync_corrected.pd2   every pulse, corrected phase
  <name>_analysis.png         sync timeline, corrected PRPD, extracted waveforms
  rectifier_log.csv           one line per file: frequency and its source, sync-loss
                              windows, anchoring, counts, cluster phases, notes
  rectifier.log               running log, including any errors

REFERENCES
  The sensor name is the letters+digits at the start of the file name
  (B1_083.pd2 -> B1, Y2.062.pd2 -> Y2). B1, B2 and B3 references are built in.
  For any other sensor, put gis_<NAME>_waveform.txt (e.g. gis_Y1_waveform.txt;
  500 samples at 10 ns, exported like the others) in the "references" folder
  next to PD2Rectifier.exe, or choose an extra references folder in the window.
  A file there overrides the built-in one.

  A file whose sensor has no reference is still sync-corrected (frequency from
  its own locked sync), but no PD is extracted; the log says which reference to
  add. Once you add it, the file is processed again automatically.

RULES (same as the manual analysis; each file uses only its own data)
  - Shape match to the bay reference, upright or inverted, correlation >= 0.70.
  - Frequency from the times between matched pulses (Ti); if Ti is too uncertain
    (< 4 matches or sd > 0.01 Hz) the file's own locked-sync frequency is used.
  - Sync loss = phase steps > 12 deg between pulses; a perfectly linear stretch is
    a free-running reference, a jittering stretch after a disturbance is a lock.
  - Phase = 360 x f x t + phi0, phi0 from the file's own lock. Files that never
    locked get their drift removed; their absolute phase is unknown (flagged).
  - Waveforms and time stamps are unchanged; every output is read back and checked.

FIRST START
  - Windows SmartScreen may say "Windows protected your PC" because the program is
    not code-signed: click "More info" -> "Run anyway". Company antivirus may need
    IT to allow it.
  - Start-up takes a few seconds while the program unpacks itself.

COMMAND LINE (optional, no window)
  PD2Rectifier.exe --watch C:\in --out C:\out [--once] [--refs C:\refs] [--no-figures]
