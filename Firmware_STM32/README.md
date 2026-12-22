# STM32 firmware (Section 3.4.3, Appendix 4)

STM32CubeIDE project for the STM32F072B-DISCO board. The main program is `stm32_files/Core/Src/main.c`.

- TIM1 on PA8 makes the 40 kHz transmit signals: A burst, B chirp, C Barker-13, D m-sequence.
- TIM3 (period 95 at 48 MHz) starts the 12-bit ADC at 500 kS/s; DMA stores 4000 samples (8 ms).
- Beacon inputs: PA1, PA4, PA5 and PC3.
- USB commands: `1`-`4` capture one beacon, `a`-`d` select the signal. Each record starts with 0x5AA5 and the number of samples.

To build: import `stm32_files` in STM32CubeIDE as an existing project, then Build and Run.
The folders `Drivers` and `Middlewares` are from STMicroelectronics and Arm, under their own licences.
