// Raspberry Pi Pico / Arduino program: reads buttons connected to GPIO pins and sends the changes
// of their state via the serial port, as lines "<pin>:1" (pressed) and "<pin>:0" (released)
//
// A button connects the pin to the supply voltage of the board (Pico: 3.3 V, never 5 V); the pin
// needs a pull-down resistor. Circuit: https://neuroanalyzer.org/tutorials/neurotester-ftt.html

const int pins[] = {27, 28};           // pins of the buttons; Arduino Uno / Nano: e.g. {2, 3}
const int nPins = sizeof(pins) / sizeof(pins[0]);
const unsigned long debounceDelay = 15; // [ms] changes that follow a change are ignored for this time

int state[nPins];                      // last state sent
unsigned long changeTime[nPins];       // time of the last change sent

void setup() {
  for (int i = 0; i < nPins; i++) {
    pinMode(pins[i], INPUT);
    state[i] = LOW;
    changeTime[i] = 0;
  }
  Serial.begin(115200);
}

void loop() {
  for (int i = 0; i < nPins; i++) {
    // a change is sent at once, so its time is exact; the bouncing that follows is ignored
    if (millis() - changeTime[i] < debounceDelay) continue;
    int reading = digitalRead(pins[i]);
    if (reading != state[i]) {
      state[i] = reading;
      changeTime[i] = millis();
      // the whole line in one write, so that it is not received in parts
      char line[16];
      snprintf(line, sizeof(line), "%d:%d\r\n", pins[i], reading == HIGH ? 1 : 0);
      Serial.print(line);
    }
  }
}
