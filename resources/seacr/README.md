# Optional SEACR dependency

This directory intentionally does not redistribute SEACR.

Before moving the project to an offline server, download the official
`SEACR_1.3.sh` script from:

https://github.com/FredHutch/SEACR

Place it at:

`resources/seacr/SEACR_1.3.sh`

Then set `peak_calling.seacr.enabled: true` in `config/config.yaml`.
The pipeline invokes the official five-argument SEACR 1.3 interface and accepts
either a matched control bedGraph or the configured numeric threshold.

