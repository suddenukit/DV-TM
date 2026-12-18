Frequency domain beamformers written in MATLAB. Algorithms include RDA, CSA, and F-k migration.

The software is provided free of charge.
If the use of this code, or its variants results in a publication, we kindly ask you to cite the appropriate papers provided below.

## Algorithms
Implementations for the following algorithms are located in the `algorithms` folder, with their corresponding citations: 

### Range-Doppler Algorithm (RDA)
- Monostatic RDA - `rda_mono.m`, and Multistatic RDA - `rda_multi.m` - implement the RDA algorithms described in 

        @article{jakovljevic2022adaptation,
            title={Adaptation of range-doppler algorithm for efficient beamforming of monostatic and multistatic ultrasound signals},
            author={Jakovljevic, Marko and Michaelides, Roger and Biondi, Ettore and Hyun, Dongwoon and Zebker, Howard A and Dahl, Jeremy J},
            journal={IEEE transactions on ultrasonics, ferroelectrics, and frequency control},
            volume={69},
            number={11},
            pages={3165--3178},
            year={2022},
            publisher={IEEE}
}

### Chirp Scaling Algorithm (CSA)
- Monostatic CSA for conventional and chirp transmits - `csa_mono.m` and `csa_mono_chirp.m`, and Multistatic CSA for conventional and chirp transmits - `csa_multi.m` and `csa_multi_chirp.m` - implemented as described in 

        @article{zhuang2026fourier,
        title={Fourier Beamforming of Ultrasound Signals From Chirp Transmits Using the Chirp Scaling Algorithm},
        author={Zhuang, Louise and Schoen Jr, Scott and Dahl, Jeremy and Jakovljevic, Marko},
        journal={Ultrasonic Imaging},
        pages={01617346261441787},
        year={2026},
        publisher={SAGE Publications Sage CA: Los Angeles, CA}
        }

### f-k (Stolt) Migration 
- Multistatic f-k migration - `fk_multi.m` - implements the algorithm described in 

        @ARTICLE{Hunter08,
        title={The wavenumber algorithm for full-matrix imaging using an ultrasonic array},
        author={Hunter, Alan J and Drinkwater, Bruce W and Wilcox, Paul D},
        journal={IEEE transactions on ultrasonics, ferroelectrics, and frequency control},
        volume={55},
        number={11},
        pages={2450--2462},
        year={2008},
        publisher={IEEE}
        }

Implementations of the algorithms for Virtual Source (VS) reconstruction (also referred to as retrospective transmit beamforming - RTB) from IQ data are located in the `VS_BF` subdirectory, with their corresponding citations:

### RDA VS
- RDA for virtual sources - `rda_vs_iq.m` as described in 

        @article{jakovljevic2026power,
        title={Power-efficient retrospective transmit beamforming in range-Doppler frequency domain},
        author={Jakovljevic, Marko and Schoen, Scott and Wang, Michael and Wang, Xiaohong and Thomenius, Kai and Samir, Anthony E},
        journal={IEEE Transactions on Ultrasonics},
        year={2026},
        publisher={IEEE}
        }

### f-k (Stolt) Migration VS
- f-k migration for virtual sources - `fk_vs_iq.m` - implements the algorithm described in 

        @article{moghimirad2016synthetic,
        title={Synthetic aperture ultrasound Fourier beamformation using virtual sources},
        author={Moghimirad, Elahe and Hoyos, Carlos A Villag{\'o}mez and Mahloojifar, Ali and Asl, Babak Mohammadzadeh and Jensen, J{\o}rgen Arendt},
        journal={IEEE transactions on ultrasonics, ferroelectrics, and frequency control},
        volume={63},
        number={12},
        pages={2018--2030},
        year={2016},
        publisher={IEEE}
        }

### DAS VS
- Delay-and-Sum for virtual sources - `focus_vs_iq.m` - implements the algorithm described in 

        @article{bae2000study,
        title={A study of synthetic-aperture imaging with virtual source elements in B-mode ultrasound imaging systems},
        author={Bae, Moo-Ho and Jeong, Mok-Kun},
        journal={IEEE transactions on ultrasonics, ferroelectrics, and frequency control},
        volume={47},
        number={6},
        pages={1510--1519},
        year={2000},
        publisher={IEEE}
        }

## Examples
Example scripts that call all of the above beamforming functions are located in `examples`.
Delay-and-sum (DAS) beamforming is used as a reference method and is implemented using the focusfun_public library, which is included here for convenience.

- `ptTargets_monostatic_acq.m` - Runs a multistatic Field II sim with 5 point targets (specified in `genFieldIIData.m`) and uses only the monostatic channel data for beamforming using monostatic delay and sum (DAS), RDA, and CSA. 

- `ptTargets_multistatic_acq.m` - Runs a multistatic Field II sim with 5 point targets (specified in `genFieldIIData.m`) and beamforms the data using multistatic DAS, RDA, CSA, and f-k migration. 

- `ptTargets_VS.m` - Runs Field II to simulate a VS acquisition and beamforms the data using the VS versions of DAS, RDA, and f-k migration. 

NOTE: To run the examples make sure to add FIELD II simulator code to the MATLAB path. FIELD II can be downloaded free of charge from https://field-ii.dk/ 
