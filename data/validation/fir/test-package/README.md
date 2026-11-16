# Fir validation package

Historical software and test drivers used for the recorded Fir acceptance run:

- `software_r002/`: the original solver snapshot, examples, documentation and validation records.
- `acceptance.py`: the compute-node acceptance and checkpoint/restart test.
- `allocation.py`: records and verifies continuation across Slurm allocations.
- `driver.sh`: loads the Fir environment and launches the test.
- `ARCHIVE_CHECKSUMS.json`: hashes of the original archives before extraction.

The historical files are preserved byte for byte. The nested software archive has been expanded into `software_r002/`. The historical driver still refers to its original ZIP when recording the release checksum; it is retained as execution evidence. Use the current [reproduction instructions](../../../../docs/REPRODUCIBILITY.md) and `code/` commands for new runs.
