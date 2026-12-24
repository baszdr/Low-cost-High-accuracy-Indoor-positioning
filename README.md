# System cost (Appendix 12)

The parts for one system with four beacons cost about **70 EUR** (70.85 EUR).

| Part of the system | Quantity | Cost (EUR) |
| --- | :---: | ---: |
| Transmitter, components | 1 | 12.84 |
| Beacons, components | 4 | 20.08 |
| Main hub, components | 1 | 2.57 |
| 32F072BDISCOVERY board | 1 | 10.64 |
| RJ12 cables, 3 m | 4 | 10.68 |
| Printed circuit boards | 3 orders of 5 | 14.04 |
| **Total** | | **70.85** |

## Parts

| Part | Quantity | Unit price (EUR) | Total (EUR) | Price source |
| --- | :---: | ---: | ---: | --- |
| STM32 board 32F072BDISCOVERY | 1 | 10.64 | 10.64 | Mouser |
| Ultrasonic transducer MA40S4S | 1 | 5.62 | 5.62 | DigiKey |
| Dual operational amplifier NE5532P | 1 | 0.74 | 0.74 | DigiKey |
| Toggle switch 100SP1T1B1M2QEH | 1 | 2.90 | 2.90 | DigiKey |
| Electrolytic capacitor 100 µF | 2 | 0.30 | 0.60 | estimate |
| MEMS microphone SPV0142LR5H-1 | 4 | 1.09 | 4.36 | DigiKey |
| Operational amplifier TLV365DBVR | 4 | 1.55 | 6.20 | DigiKey |
| RJ12 socket (6P6C) | 8 | 0.40 | 3.20 | Ormix |
| Ceramic capacitor 0805 | 28 | 0.09 | 2.52 | Altium BOM |
| Resistor 0805 | 24 | 0.04 | 0.96 | Altium BOM |
| Pin header, 2 pins | 19 | 0.41 | 7.79 | Altium BOM |
| Pin header, 3 and 6 pins | 6 | 0.10 | 0.60 | Altium BOM |
| RJ12 cable, 3 m | 4 | 2.67 | 10.68 | Goobay |
| PCB, order of 5 boards | 3 | 4.68 | 14.04 | NextPCB |
| **Total** | | | **70.85** | |

## Notes

- The quantities are counted from the schematics in [Altium_designer_files](../Altium_designer_files).
- Prices were collected from September to December 2026, without delivery. DigiKey, Mouser, Altium BOM and NextPCB prices are without VAT.
- "Altium BOM" means the supplier prices in the Altium Designer bill of materials.
- USD and GBP prices were converted with the ECB rate of 23 December 2026.
- Not included: computer, ±15 V laboratory power supply and beacon stands.

## File

[system_cost.xlsx](system_cost.xlsx) has the same tables with formulas. Change a price or a quantity on the sheet `Parts`, and the totals on both sheets are calculated again.
