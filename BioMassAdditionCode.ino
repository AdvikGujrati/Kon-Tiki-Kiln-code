#include <WiFi.h>
#include <WebServer.h>
#include <max6675.h>
#include <LittleFS.h>

// =================================================
// CONFIRMED WORKING PIN CONFIGURATION
// =================================================

#define SCK_PIN 18
#define SO_PIN  19

#define CS1_PIN 5
#define CS2_PIN 16
#define CS3_PIN 17

MAX6675 probe1(SCK_PIN, CS1_PIN, SO_PIN);
MAX6675 probe2(SCK_PIN, CS2_PIN, SO_PIN);
MAX6675 probe3(SCK_PIN, CS3_PIN, SO_PIN);

// =================================================
// WI-FI ACCESS POINT
// =================================================

const char* ssid = "Biochar_Kiln";
const char* password = "12345678";

WebServer server(80);

// =================================================
// LOGGING SETTINGS
// =================================================

#define LOG_INTERVAL 1000  // Log every 1 second

bool testRunning = false;

unsigned long testStartMillis = 0;
unsigned long lastLogMillis = 0;
unsigned long sampleCount = 0;
unsigned long biomassEventCount = 0;

int startDay = 0;
int startMonth = 0;
int startYear = 0;

int startHour = 0;
int startMinute = 0;
int startSecond = 0;

float temp1 = 0;
float temp2 = 0;
float temp3 = 0;

// =================================================
// DATE AND TIME FUNCTIONS
// =================================================

bool isLeapYear(int year)
{
  if (year % 400 == 0)
  {
    return true;
  }

  if (year % 100 == 0)
  {
    return false;
  }

  if (year % 4 == 0)
  {
    return true;
  }

  return false;
}

int daysInMonth(int month, int year)
{
  if (month == 1) return 31;
  if (month == 2) return isLeapYear(year) ? 29 : 28;
  if (month == 3) return 31;
  if (month == 4) return 30;
  if (month == 5) return 31;
  if (month == 6) return 30;
  if (month == 7) return 31;
  if (month == 8) return 31;
  if (month == 9) return 30;
  if (month == 10) return 31;
  if (month == 11) return 30;
  if (month == 12) return 31;

  return 30;
}

void calculateCurrentDateTime(
  int &day,
  int &month,
  int &year,
  int &hour,
  int &minute,
  int &second
)
{
  unsigned long elapsedSeconds =
    (millis() - testStartMillis) / 1000;

  second = startSecond + elapsedSeconds;
  minute = startMinute + (second / 60);
  second = second % 60;

  hour = startHour + (minute / 60);
  minute = minute % 60;

  day = startDay + (hour / 24);
  hour = hour % 24;

  month = startMonth;
  year = startYear;

  while (day > daysInMonth(month, year))
  {
    day -= daysInMonth(month, year);
    month++;

    if (month > 12)
    {
      month = 1;
      year++;
    }
  }
}

String getCurrentDate()
{
  int d;
  int m;
  int y;
  int h;
  int min;
  int s;

  calculateCurrentDateTime(
    d,
    m,
    y,
    h,
    min,
    s
  );

  char buffer[20];

  sprintf(
    buffer,
    "%02d/%02d/%04d",
    d,
    m,
    y
  );

  return String(buffer);
}

String getCurrentTime()
{
  int d;
  int m;
  int y;
  int h;
  int min;
  int s;

  calculateCurrentDateTime(
    d,
    m,
    y,
    h,
    min,
    s
  );

  char buffer[20];

  sprintf(
    buffer,
    "%02d:%02d:%02d",
    h,
    min,
    s
  );

  return String(buffer);
}

// =================================================
// TEMPERATURE READING
// =================================================

void readTemperatures()
{
  temp1 = probe1.readCelsius();
  temp2 = probe2.readCelsius();
  temp3 = probe3.readCelsius();
}

// =================================================
// CSV FUNCTIONS
// =================================================

bool createCSV()
{
  if (LittleFS.exists("/temperature_log.csv"))
  {
    LittleFS.remove("/temperature_log.csv");
  }

  File file = LittleFS.open(
    "/temperature_log.csv",
    FILE_WRITE
  );

  if (!file)
  {
    Serial.println("CSV creation failed");
    return false;
  }

  file.println(
    "Date,Time,Thermocouple_1_C,"
    "Thermocouple_2_C,Thermocouple_3_C,Event"
  );

  file.close();

  return true;
}

bool writeCSVRow(const char* eventName)
{
  readTemperatures();

  File file = LittleFS.open(
    "/temperature_log.csv",
    FILE_APPEND
  );

  if (!file)
  {
    Serial.println("CSV write failed");
    return false;
  }

  file.print(getCurrentDate());
  file.print(",");

  file.print(getCurrentTime());
  file.print(",");

  file.print(temp1, 2);
  file.print(",");

  file.print(temp2, 2);
  file.print(",");

  file.print(temp3, 2);
  file.print(",");

  file.println(eventName);

  file.close();

  return true;
}

void logTemperatureSample()
{
  if (writeCSVRow("SAMPLE"))
  {
    sampleCount++;

    Serial.print("Logged sample ");
    Serial.println(sampleCount);
  }
}

bool logBiomassEvent()
{
  if (writeCSVRow("BIOMASS_ADDED"))
  {
    biomassEventCount++;

    Serial.print("Logged biomass addition ");
    Serial.println(biomassEventCount);

    return true;
  }

  return false;
}

// =================================================
// WEBPAGE
// =================================================

String webpage()
{
  String html = R"rawliteral(
<!DOCTYPE html>
<html lang="en">

<head>
<meta charset="UTF-8">

<meta
  name="viewport"
  content="width=device-width, initial-scale=1"
>

<title>Biochar Kiln Monitor</title>

<style>
* {
  box-sizing: border-box;
}

body {
  margin: 0;
  padding: 18px;
  background: #edf3ef;
  color: #18332a;
  font-family: Arial, sans-serif;
  text-align: center;
}

.container {
  width: 100%;
  max-width: 760px;
  margin: 0 auto;
}

h1 {
  margin: 8px 0 5px;
  font-size: 28px;
}

.subtitle {
  margin-bottom: 22px;
  color: #61736b;
  font-size: 15px;
}

.probe-grid {
  display: grid;
  grid-template-columns: repeat(3, 1fr);
  gap: 12px;
}

.card {
  margin: 14px 0;
  padding: 20px;
  background: white;
  border-radius: 16px;
  box-shadow: 0 5px 18px rgba(0, 0, 0, 0.08);
}

.probe-grid .card {
  margin: 0;
}

.probe-name {
  margin-bottom: 9px;
  color: #61736b;
  font-size: 17px;
  font-weight: bold;
}

.temperature {
  font-size: 36px;
  font-weight: bold;
}

.unit {
  margin-left: 3px;
  color: #61736b;
  font-size: 19px;
}

.status-grid {
  display: grid;
  grid-template-columns: repeat(3, 1fr);
  gap: 12px;
}

.status-label {
  margin-bottom: 7px;
  color: #61736b;
  font-size: 13px;
  font-weight: bold;
}

.status-value {
  font-size: 19px;
  font-weight: bold;
}

.controls {
  margin: 14px 0;
}

button {
  margin: 5px 3px;
  padding: 14px 18px;
  border: 0;
  border-radius: 10px;
  background: #28684f;
  color: white;
  font-size: 16px;
  font-weight: bold;
  cursor: pointer;
}

button.stop {
  background: #a64242;
}

button.secondary {
  background: #687a73;
}

button.biomass {
  display: block;
  width: 100%;
  margin: 15px 0;
  padding: 20px;
  background: #d36b22;
  font-size: 20px;
}

button:disabled {
  cursor: not-allowed;
  opacity: 0.45;
}

#eventMessage {
  min-height: 25px;
  margin: 7px 0;
  color: #a34c10;
  font-weight: bold;
}

.interval-note {
  margin-top: 12px;
  color: #61736b;
  font-size: 14px;
}

@media (max-width: 600px) {
  .probe-grid {
    grid-template-columns: 1fr;
  }

  .status-grid {
    grid-template-columns: 1fr;
  }

  button:not(.biomass) {
    width: calc(50% - 10px);
  }
}
</style>
</head>

<body>

<div class="container">
  <h1>Biochar Kiln Monitor</h1>

  <div class="subtitle">
    Three-probe temperature logger
  </div>

  <div class="probe-grid">
    <div class="card">
      <div class="probe-name">Probe 1</div>

      <span id="t1" class="temperature">0.00</span>
      <span class="unit">&deg;C</span>
    </div>

    <div class="card">
      <div class="probe-name">Probe 2</div>

      <span id="t2" class="temperature">0.00</span>
      <span class="unit">&deg;C</span>
    </div>

    <div class="card">
      <div class="probe-name">Probe 3</div>

      <span id="t3" class="temperature">0.00</span>
      <span class="unit">&deg;C</span>
    </div>
  </div>

  <div class="card">
    <div class="status-grid">
      <div>
        <div class="status-label">STATUS</div>

        <div id="status" class="status-value">
          STOPPED
        </div>
      </div>

      <div>
        <div class="status-label">SAMPLES</div>

        <div id="samples" class="status-value">
          0
        </div>
      </div>

      <div>
        <div class="status-label">
          BIOMASS ADDITIONS
        </div>

        <div id="biomassEvents" class="status-value">
          0
        </div>
      </div>
    </div>

    <div class="interval-note">
      Logging interval: 1 second
    </div>
  </div>

  <div class="controls">
    <button onclick="startTest()">
      START TEST
    </button>

    <button
      class="stop"
      onclick="stopTest()"
    >
      STOP TEST
    </button>
  </div>

  <button
    id="biomassButton"
    class="biomass"
    onclick="addBiomass()"
    disabled
  >
    BIOMASS ADDED
  </button>

  <div id="eventMessage"></div>

  <div class="controls">
    <button
      class="secondary"
      onclick="location.href='/download'"
    >
      DOWNLOAD CSV
    </button>

    <button
      class="secondary"
      onclick="clearMemory()"
    >
      CLEAR MEMORY
    </button>
  </div>
</div>

<script>
function showMessage(message, isError)
{
  const element =
    document.getElementById("eventMessage");

  element.textContent = message;

  if (isError)
  {
    element.style.color = "#a64242";
  }
  else
  {
    element.style.color = "#a34c10";
  }

  setTimeout(function()
  {
    element.textContent = "";
  }, 3000);
}

function processTextResponse(response)
{
  return response.text().then(function(message)
  {
    if (!response.ok)
    {
      throw new Error(message);
    }

    return message;
  });
}

function startTest()
{
  const d = new Date();

  const url =
    "/start?day=" + d.getDate() +
    "&month=" + (d.getMonth() + 1) +
    "&year=" + d.getFullYear() +
    "&hour=" + d.getHours() +
    "&minute=" + d.getMinutes() +
    "&second=" + d.getSeconds();

  fetch(url)
    .then(processTextResponse)
    .then(function(message)
    {
      showMessage(message, false);
      updateData();
    })
    .catch(function(error)
    {
      showMessage(error.message, true);
    });
}

function stopTest()
{
  fetch("/stop")
    .then(processTextResponse)
    .then(function(message)
    {
      showMessage(message, false);
      updateData();
    })
    .catch(function(error)
    {
      showMessage(error.message, true);
    });
}

function addBiomass()
{
  const button =
    document.getElementById("biomassButton");

  button.disabled = true;

  fetch("/biomass")
    .then(processTextResponse)
    .then(function(message)
    {
      showMessage(message, false);
      updateData();
    })
    .catch(function(error)
    {
      showMessage(error.message, true);
      updateData();
    });
}

function clearMemory()
{
  const confirmed =
    confirm("Delete the stored CSV data?");

  if (!confirmed)
  {
    return;
  }

  fetch("/clear")
    .then(processTextResponse)
    .then(function(message)
    {
      showMessage(message, false);
      updateData();
    })
    .catch(function(error)
    {
      showMessage(error.message, true);
    });
}

function updateData()
{
  fetch("/data")
    .then(function(response)
    {
      return response.json();
    })
    .then(function(data)
    {
      document.getElementById("t1").textContent =
        data.t1;

      document.getElementById("t2").textContent =
        data.t2;

      document.getElementById("t3").textContent =
        data.t3;

      document.getElementById("status").textContent =
        data.status;

      document.getElementById("samples").textContent =
        data.samples;

      document.getElementById(
        "biomassEvents"
      ).textContent = data.biomassEvents;

      document.getElementById(
        "biomassButton"
      ).disabled = data.status !== "RUNNING";
    })
    .catch(function()
    {
      document.getElementById("status").textContent =
        "DISCONNECTED";

      document.getElementById(
        "biomassButton"
      ).disabled = true;
    });
}

updateData();

setInterval(
  updateData,
  1000
);
</script>

</body>
</html>
)rawliteral";

  return html;
}

// =================================================
// SERVER HANDLERS
// =================================================

void handleStart()
{
  startDay =
    server.arg("day").toInt();

  startMonth =
    server.arg("month").toInt();

  startYear =
    server.arg("year").toInt();

  startHour =
    server.arg("hour").toInt();

  startMinute =
    server.arg("minute").toInt();

  startSecond =
    server.arg("second").toInt();

  testStartMillis = millis();
  lastLogMillis = millis();

  sampleCount = 0;
  biomassEventCount = 0;

  if (!createCSV())
  {
    server.send(
      500,
      "text/plain",
      "Could not create the CSV file."
    );

    return;
  }

  testRunning = true;

  // Record the first temperature sample immediately.
  logTemperatureSample();

  server.send(
    200,
    "text/plain",
    "Test started."
  );
}

void handleStop()
{
  testRunning = false;

  server.send(
    200,
    "text/plain",
    "Test stopped."
  );
}

void handleBiomass()
{
  if (!testRunning)
  {
    server.send(
      409,
      "text/plain",
      "Start the test before recording biomass."
    );

    return;
  }

  if (!logBiomassEvent())
  {
    server.send(
      500,
      "text/plain",
      "Could not save the biomass event."
    );

    return;
  }

  server.send(
    200,
    "text/plain",
    "Biomass addition recorded."
  );
}

void handleDownload()
{
  if (!LittleFS.exists("/temperature_log.csv"))
  {
    server.send(
      404,
      "text/plain",
      "No CSV file is available."
    );

    return;
  }

  File file = LittleFS.open(
    "/temperature_log.csv",
    FILE_READ
  );

  if (!file)
  {
    server.send(
      500,
      "text/plain",
      "Could not open the CSV file."
    );

    return;
  }

  server.sendHeader(
    "Content-Disposition",
    "attachment; filename=Biochar_Temperature_Log.csv"
  );

  server.streamFile(
    file,
    "text/csv"
  );

  file.close();
}

void handleClear()
{
  if (LittleFS.exists("/temperature_log.csv"))
  {
    LittleFS.remove("/temperature_log.csv");
  }

  sampleCount = 0;
  biomassEventCount = 0;
  testRunning = false;

  server.send(
    200,
    "text/plain",
    "Memory cleared."
  );
}

void handleData()
{
  readTemperatures();

  String json = "{";

  json += "\"t1\":\"";
  json += String(temp1, 2);
  json += "\",";

  json += "\"t2\":\"";
  json += String(temp2, 2);
  json += "\",";

  json += "\"t3\":\"";
  json += String(temp3, 2);
  json += "\",";

  json += "\"samples\":";
  json += String(sampleCount);
  json += ",";

  json += "\"biomassEvents\":";
  json += String(biomassEventCount);
  json += ",";

  json += "\"status\":\"";

  if (testRunning)
  {
    json += "RUNNING";
  }
  else
  {
    json += "STOPPED";
  }

  json += "\"";
  json += "}";

  server.send(
    200,
    "application/json",
    json
  );
}

// =================================================
// SETUP
// =================================================

void setup()
{
  Serial.begin(115200);
  delay(1000);

  if (!LittleFS.begin(true))
  {
    Serial.println("LittleFS ERROR");
    return;
  }

  Serial.println("LittleFS Started");

  WiFi.mode(WIFI_AP);

  bool success = WiFi.softAP(
    ssid,
    password
  );

  if (success)
  {
    Serial.println(
      "WiFi Access Point started"
    );

    Serial.print("SSID: ");
    Serial.println(ssid);

    Serial.print("Password: ");
    Serial.println(password);

    Serial.print("AP IP address: ");
    Serial.println(WiFi.softAPIP());
  }
  else
  {
    Serial.println(
      "Failed to start Access Point"
    );
  }

  server.on(
    "/",
    []()
    {
      server.send(
        200,
        "text/html",
        webpage()
      );
    }
  );

  server.on(
    "/start",
    handleStart
  );

  server.on(
    "/stop",
    handleStop
  );

  server.on(
    "/biomass",
    handleBiomass
  );

  server.on(
    "/download",
    handleDownload
  );

  server.on(
    "/clear",
    handleClear
  );

  server.on(
    "/data",
    handleData
  );

  server.begin();

  Serial.println(
    "Web Server Started"
  );
}

// =================================================
// LOOP
// =================================================

void loop()
{
  server.handleClient();

  if (
    testRunning &&
    millis() - lastLogMillis >= LOG_INTERVAL
  )
  {
    // Maintain a stable one-second schedule.
    lastLogMillis += LOG_INTERVAL;

    logTemperatureSample();
  }
}