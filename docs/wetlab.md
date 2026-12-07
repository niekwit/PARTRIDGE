# Wet lab protocol

You need good quality bulk genomic DNA from the tissue of interest.

## Materials

- High quality DNA extracted from the tissue of interest. Only DNA directly extracted from fresh,
  red-blood-cell-lysed bone marrow has been tested.
- Qiagen AllPrep Kit
- xGen DNA Library Prep EZ UNI Kit
- xGen UDI-UMI full length adapters
- xGen Blocking Primers for UDI-UMI full length adapters
- xGen Hybridisation Kit
- Biotinylated hybridisation capture probes at 1 µM final concentration (the summed
  concentration of all probes, not per probe), see below
- Human COT DNA
- Qubit HS DNA Assay
- Bioanalyzer HS DNA Assay

## Equipment

- NanoDrop
- Two thermocyclers
- Bioanalyzer
- Qubit
- SpeedVac

## Biotinylated hybridisation capture probes

Order these oligos with a 5' or 3' biotinylation (Sigma was used):

```text
5'-TGTTGGGAGCCGCGCCCACATTCGCCGTTACAAGATGGCGCTGACAGCTGTGTTCTAAGTGGTAAACAAATAATCTGCGCATGTGCCAAGGGTATCTTATGACTACTTGTGCTCTGCCT-3'
5'-TGTGGGGAGCCGCCCCCACATTCGCCGTTGCAAGATGGCGCTGACATCCTGTGTTCTAAGTGGTAAACAAATAATCTGCGCATGTGCCAAGGGTAGTTCTCCACCCCATGTGCTCTGCC-3'
5'-TCTTGCTCTCTTGCTTCTTGCACTCTGGCTCCTGAAGATGTAAGTAATAAAGCTTTGCCGCAGAAGATTCTGGTCTGTGGTGTTCTTCCTGGCCGGTCGTGAGAACGCGTCTAATAACA-3'
5'-GCAATAGAGCTCTTGCTCTCTTGCTCTCTGGCTCCTGAAGATGTAAGCAATAAAGTTTTGCCGCAGAAGATTCCGGTTTGTTGCGTTCTTCCTGGCCGGTCGCGAGAACGCGTGTAAGA-3'
```

## Protocol

Follow the xGen protocol, with these deviations:

1. Fragment for 1 minute less than the time recommended for 350 bp fragments, to get slightly
   longer fragments.
2. After ligating the full length adapters, clean up by adding 48 µl AMPure XP beads to each
   sample, and pool samples directly, with 500 ng to 4 µg of DNA per pool.
3. Dry the samples in a SpeedVac after eluting the DNA.
4. For hybridisation, use 4 µl of the 1 µM pooled capture probes (4 pmol) and follow the xGen
   protocol.
5. After washing, amplify with 11 PCR cycles in total.

Tell the sequencing facility that the UMI barcodes need special sequencing settings (see the xGen
protocol).
