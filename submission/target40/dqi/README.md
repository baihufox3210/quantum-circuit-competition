# DQI measure-first experiment

The 889-qubit QV2 m4 circuit was screened for unconditional write-only gate runs that end in an X-basis measurement. A run can move the measurement from the last write to the first. Its Toffolis become classically conditioned CZ gates, with the classical measurement record copied at its original position. A small paired-outcome simulation checked values, phases and the copied record.

The full-circuit screen found one eligible run containing one Toffoli. Relative to 333,238.01 mean Toffolis, this saves about 0.00030% of DQI cost. No new circuit was selected or sent to the full verifier.

The identity is credited to Kirill Tymchishin and Md. Hamid Hosen. [James Barlow’s QHDL measure-first documentation and implementation](https://github.com/manwithacat/vqcc-tools/blob/c2d4c3fa921de70157108fb6097aef6d26327ed3/scripts/qhdl_measure_first.py)

The local scanner reads KMX in order to avoid expanding the full operand table into NumPy arrays. The score remains based on the unchanged QV2 m4 circuit.
