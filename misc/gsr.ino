// Arduino program: reads the Grove GSR sensor and sends skin conductance [uS] via the serial port,
// 50 times per second, as lines "gsr:<conductance>"
//
// Check after uploading (NeuroAnalyzer: edar()):
// - electrodes not worn: the signal should be close to 0 uS; if it is clearly above 0, the
//   calibration value is too high; if it stays at 0 also when the electrodes are worn, the
//   calibration value is too low (or the sensor is not connected properly)
// - a 60 s recording should take 60 s between the two beeps; if it takes longer, the samples
//   arrive slower than 50 Hz

const int gsrPin = A0;
// serial reading of the unworn sensor; differs between sensors, see
// https://wiki.seeedstudio.com/Grove-GSR_Sensor/
const float calibration = 270;
const unsigned long period = 20000;  // [us] 20 ms per sample: sampling rate is 50 Hz

unsigned long t0;                    // start of the current sample

void setup() {
  Serial.begin(19200);
  t0 = micros();
}

void loop() {
  // average all readings made during the sample: 20 ms is one cycle of 50 Hz mains noise
  unsigned long sum = 0;
  unsigned int n = 0;
  do {
    sum += analogRead(gsrPin);
    n++;
  } while (micros() - t0 < period);
  t0 += period;                      // fixed schedule: no drift
  float reading = (float)sum / n;

  // conductance = 1 / resistance; resistance [Ohm] = (1024 + 2 * reading) * 10000 / (calibration - reading)
  float conductance = 1e6 * (calibration - reading) / ((1024 + 2 * reading) * 10000);
  if (conductance < 0) conductance = 0;  // reading above the calibration value

  Serial.print("gsr:");
  Serial.println(conductance, 4);
}
