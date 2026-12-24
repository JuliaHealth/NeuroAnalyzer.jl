// Two-point Pinch Test (TPT)
// Arduino program: reads the Grove 3-axis accelerometer (MMA7660, +-1.5 g) and sends the data via
// the serial port, 50 times per second, as lines "tpt: <x> <y> <z> <ax> <ay> <az>":
// raw values of the sensor (-32 to 31, 21 per g) and accelerations [m/s2]
//
// Check after uploading (NeuroAnalyzer: tpt()):
// - sensor lying still and flat: one axis should be about +-9.8 m/s2, the other two about 0;
//   all values equal to 0: the sensor is not connected (the library does not report an error)
// - a 60 s recording should take 60 s between the two beeps; if it takes longer, the samples
//   arrive slower than 50 Hz

#include <Wire.h>
#include "MMA7660.h"

MMA7660 accelerometer;

const float scale = 9.80665 / 21;    // raw value -> [m/s2]
const unsigned long period = 20000;  // [us] 20 ms per sample: sampling rate is 50 Hz
unsigned long t0;                    // start of the current sample

void setup() {
  accelerometer.init();
  // init() sets 32 samples/s, less than the 50 Hz of the recording: use 120 samples/s
  // (the registers can be written only in the stand-by mode)
  accelerometer.setMode(MMA7660_STAND_BY);
  accelerometer.setSampleRate(AUTO_SLEEP_120);
  accelerometer.setMode(MMA7660_ACTIVE);
  Serial.begin(19200);
  t0 = micros();
}

void loop() {
  // one reading for both the raw values and the accelerations
  int8_t x, y, z;
  accelerometer.getXYZ(&x, &y, &z);

  Serial.print("tpt: ");
  Serial.print(x);
  Serial.print(" ");
  Serial.print(y);
  Serial.print(" ");
  Serial.print(z);
  Serial.print(" ");
  // 2 decimals (the step of the sensor is 0.47 m/s2): longer lines take over 20 ms at 19200 baud
  Serial.print(x * scale, 2);
  Serial.print(" ");
  Serial.print(y * scale, 2);
  Serial.print(" ");
  Serial.println(z * scale, 2);

  // wait for the next sample; fixed schedule: no drift
  while (micros() - t0 < period) {}
  t0 += period;
}
