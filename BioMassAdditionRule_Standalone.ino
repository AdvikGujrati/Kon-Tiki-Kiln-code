#include <WiFi.h>
#include <WebServer.h>
#include <max6675.h>
#include <LittleFS.h>
#include <time.h>
#ifndef THERMAL_RULE_H
#define THERMAL_RULE_H
#include <stdint.h>
#include <math.h>

// Paper constants. Temperatures and reference are in Celsius.
class ThermalRule {
public:
  static constexpr float referenceC = 33.25f;
  static constexpr float threshold = 0.15f;
  static constexpr uint32_t cooldownMs = 48000UL;
  struct Result {
    bool ready = false;
    bool fired = false;
    float smoothed = NAN;
    float peakUsed = NAN;  // Peak used for THIS decision, before a trigger resets it.
    float decline = NAN;
  };
  void reset() {
    resetSignal();
    hasFired = false;
    lastFire = 0;
  }
  // On a missing/invalid TC1 reading, discard filter and peak history.
  // Preserve the last trigger time, so recovery cannot bypass the cooldown.
  void resetSignal() {
    rawCount = medianCount = rawPos = medianPos = 0;
    peak = NAN;
  }
  uint32_t remainingMs(uint32_t now) const {
    uint32_t elapsed = now - lastFire; // Unsigned subtraction handles millis rollover.
    return hasFired && elapsed < cooldownMs ? cooldownMs - elapsed : 0;
  }
  float runningPeak() const { return peak; }
  Result update(float temperature, uint32_t now, bool enabled) {
    Result r;
    if (!isfinite(temperature) || temperature < 0 || temperature > 1023.75f) {
      resetSignal();
      return r;
    }
    raw[rawPos] = temperature;
    rawPos = (rawPos + 1) % 3;
    if (rawCount < 3) ++rawCount;
    if (rawCount < 3) return r;
    float a = raw[0], b = raw[1], c = raw[2];
    if (a > b) swap(a, b);
    if (b > c) swap(b, c);
    if (a > b) swap(a, b);
    medians[medianPos] = b;
    medianPos = (medianPos + 1) % 3;
    if (medianCount < 3) ++medianCount;
    if (medianCount < 3) return r;
    r.ready = true;
    r.smoothed = (medians[0] + medians[1] + medians[2]) / 3.0f;
    if (!isfinite(peak) || r.smoothed > peak) peak = r.smoothed;
    r.peakUsed = peak;
    // No denominator at/below the reference: track readings but do not trigger.
    if (peak > referenceC) r.decline = (peak - r.smoothed) / (peak - referenceC);
    if (enabled && isfinite(r.decline) && r.decline >= threshold && remainingMs(now) == 0) {
      r.fired = true;
      hasFired = true;
      lastFire = now;
      peak = r.smoothed;
    }
    return r;
  }
private:
  static void swap(float &a, float &b) { float t = a; a = b; b = t; }
  float raw[3] = {}, medians[3] = {};
  uint8_t rawCount = 0, medianCount = 0, rawPos = 0, medianPos = 0;
  float peak = NAN;
  bool hasFired = false;
  uint32_t lastFire = 0;
};
#endif

#ifndef BIOCHAR_WEB_PAGE_H
#define BIOCHAR_WEB_PAGE_H
const char WEB_PAGE[] PROGMEM = R"HTML(
<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="theme-color" content="#101714">
<title>Thermal Harvest</title><style>
:root{color-scheme:dark;--bg:#101714;--panel:#1a2420;--line:#304139;--text:#edf5ee;--muted:#a5b8ab;--green:#a7db8e;--amber:#ffd28a;--red:#ffaaa2}
*{box-sizing:border-box}[hidden]{display:none!important}body{margin:0;background:var(--bg);color:var(--text);font:15px/1.4 system-ui,-apple-system,Segoe UI,sans-serif}.wrap{max-width:820px;margin:auto;padding:18px 16px 30px}
header{display:flex;align-items:center;gap:12px;margin-bottom:16px}.mark{width:42px;height:42px;flex:none;border:1px solid #56775d;border-radius:13px;background:#203329;padding:8px}.mark svg{display:block;width:100%;height:100%}h1{font-size:21px;line-height:1.1;margin:0;letter-spacing:-.03em}.eyebrow{color:var(--green);font-size:11px;font-weight:800;letter-spacing:.16em;text-transform:uppercase;margin:0 0 3px}
.status{display:flex;align-items:center;gap:10px;min-height:52px;padding:10px 13px;border:1px solid var(--line);border-radius:12px;background:var(--panel);margin-bottom:12px}.dot{width:9px;height:9px;border-radius:50%;background:var(--green);flex:none}.status strong{display:block;font-size:14px}.status p{margin:1px 0 0;color:var(--muted);font-size:12px}.status.alert{border:2px solid #ffc56a;background:#4a3217;box-shadow:0 0 0 3px #ffc56a22}.status.alert strong{color:#ffe0a9;font-size:18px;letter-spacing:.02em}.status.alert p{color:#fff0d0;font-size:13px}.status.alert .dot{width:22px;height:22px;display:grid;place-items:center;background:#ffc56a;color:#2c1c08;font-weight:900}.status.alert .dot:after{content:'!'} .status.error{border-color:#964f4d;background:#30201e}.status.error .dot{background:var(--red)}
.panel{background:var(--panel);border:1px solid var(--line);border-radius:14px}.probes{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));margin-bottom:10px}.probe{padding:14px 12px;min-width:0}.probe+.probe{border-left:1px solid var(--line)}.label{display:block;color:var(--muted);font-size:12px}.value{display:block;margin-top:4px;font-size:clamp(17px,4.7vw,27px);font-weight:700;letter-spacing:-.04em;white-space:nowrap}.value.missing{color:var(--muted)}.summary{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:8px;padding:10px 13px;margin-bottom:12px}.summary b{display:block;margin-top:2px;font-size:14px}.summary .label{font-size:11px}
.actions{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:8px}.actions button.wide{grid-column:1/-1}button{min-height:44px;border:1px solid #46604c;border-radius:10px;padding:9px 11px;background:#263a2e;color:var(--text);font:700 13px/1.2 system-ui,-apple-system,Segoe UI,sans-serif;cursor:pointer}button.primary{background:var(--green);border-color:var(--green);color:#102116}button.amber{background:var(--amber);border-color:var(--amber);color:#2b2112}button.danger{border-color:#75524c;color:#ffd0c9;background:#302321}button:disabled{background:#19221d;color:#77867b;border-color:#2c3931;cursor:not-allowed}button:focus-visible,summary:focus-visible{outline:2px solid var(--green);outline-offset:2px}
#message{margin:9px 1px 0;font-size:12px;color:var(--muted);white-space:pre-line}#message:empty{display:none}.rule{margin-top:12px;overflow:hidden}.rule summary{cursor:pointer;list-style:none;padding:11px 13px;color:var(--muted);font-size:13px;font-weight:700}.rule summary::-webkit-details-marker{display:none}.rule summary:after{content:'⌄';float:right}.rule[open] summary:after{content:'⌃'}.metrics{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px;padding:0 13px 13px}.metrics b{display:block;margin-top:2px;font-size:15px}.stale .probes,.stale .summary{opacity:.55}
@media(max-width:380px){.wrap{padding:13px 11px 24px}.probe{padding:12px 8px}.value{font-size:17px}.summary{gap:5px;padding:9px}.summary b{font-size:12px}button{font-size:12px}}
</style></head><body><main class="wrap">
<header><div class="mark" aria-hidden="true"><svg viewBox="0 0 32 32" fill="none" xmlns="http://www.w3.org/2000/svg"><path d="M16 3c3 6 9 10 9 17a9 9 0 0 1-18 0C7 13 13 9 16 3Z" stroke="#a7db8e" stroke-width="2.3"/><path d="M10 23c3-5 7-8 12-10M15 19l-5-2m7 0 1 7" stroke="#a7db8e" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/></svg></div><div><p class="eyebrow">Thermal Harvest</p><h1>Kiln monitor</h1></div></header>
<section id="banner" class="status" role="status" aria-live="polite"><span class="dot"></span><div><strong id="headline">Connecting…</strong><p id="explanation">Waiting for the ESP32.</p></div></section>
<section class="panel probes" aria-label="Live temperatures"><div class="probe"><span class="label">Upper · P1</span><strong class="value" id="t1">—</strong></div><div class="probe"><span class="label">Middle · P2</span><strong class="value" id="t2">—</strong></div><div class="probe"><span class="label">Lower · P3</span><strong class="value" id="t3">—</strong></div></section>
<section class="panel summary" aria-label="Test summary"><div><span class="label">Phase</span><b id="phase">—</b></div><div><span class="label">Samples</span><b id="samples">0</b></div><div><span class="label">Additions</span><b id="additions">0</b></div><div><span class="label">Alerts</span><b id="alerts">0</b></div></section>
<section class="actions" aria-label="Test controls"><button id="start" class="primary" disabled>Start test</button><button id="stop" class="danger" disabled>Stop test</button><button id="biomass" class="amber" disabled>Biomass added</button><button id="acknowledge" disabled>Dismiss alert only</button><button id="quench" class="wide" disabled>End layering / start quenching</button><button id="download" disabled>Download CSV</button><button id="clear" class="danger" disabled>Clear log</button></section>
<p id="message" role="status" aria-live="polite"></p>
<details class="panel rule"><summary>Rule details</summary><div class="metrics"><div><span class="label">Smoothed P1</span><b id="smoothed">—</b></div><div><span class="label">Running peak</span><b id="peak">—</b></div><div><span class="label">Decline</span><b id="decline">—</b></div><div><span class="label">Cooldown</span><b id="cooldown">—</b></div></div></details>
</main><script>
const $=id=>document.getElementById(id);
const buttons=['start','quench','stop','biomass','acknowledge','download','clear'];
let busy=false,polling=false,action=false;
const temp=v=>v===null?'—':v.toFixed(2)+'°C';
const banner=(title,body='',kind='')=>{ $('headline').textContent=title;$('explanation').textContent=body;$('explanation').hidden=!body;$('banner').className='status '+kind;$('banner').setAttribute('role',kind==='alert'?'alert':'status'); };
const disableAll=()=>{buttons.forEach(id=>$(id).disabled=true);};
const control=(id,enabled)=>{$(id).disabled=busy||!enabled;};
const render=d=>{
 document.body.classList.remove('stale');
 ['t1','t2','t3'].forEach(id=>{$(id).textContent=temp(d[id]);$(id).classList.toggle('missing',d[id]===null);});
 ['samples','additions','alerts'].forEach(id=>$(id).textContent=d[id]);
 $('phase').textContent=d.running?(d.layering?'Layering':'Quenching'):'Stopped';
 ['smoothed','peak'].forEach(id=>$(id).textContent=temp(d[id]));
 $('decline').textContent=d.decline===null?'—':d.decline.toFixed(2)+'%';
 $('cooldown').textContent=d.running&&d.layering?d.cooldown+' s':'—';
 if(!d.storageOk||d.storageError)banner('Storage problem',d.storageError||'Storage unavailable.','error');
 else if(!d.running)banner(d.hasLog?'Test complete':'Ready',d.hasLog?'Download and clear the saved log to start again.':'Start a test to begin logging.');
 else if(!d.layering)banner('Quenching','Logging continues.');
 else if(d.pending)banner('THERMAL RULE ALERT',!d.fresh||d.fault?'The 15% rule triggered earlier; the upper probe is now unavailable. Check the kiln and probe.':'Upper probe reached the 15% decline threshold. Check the kiln. Record biomass only after adding it.','alert');
 else if(!d.fresh||d.fault)banner('Upper probe unavailable','Check the probe. Rule checks are paused.','error');
 else if(!d.ready)banner('Preparing rule',d.gap?'Sampling gap detected. Rebuilding signal.':'Collecting readings.');
 else if(d.cooldown>0)banner('Monitoring',d.cooldown+' s until next alert.');
 else banner('Monitoring','Rule active.');
 control('start',!d.running&&!d.hasLog&&d.storageOk);
 control('stop',d.running);
 control('biomass',d.running&&d.layering);
 control('acknowledge',d.running&&d.pending);
 control('quench',d.running&&d.layering);
 control('download',!d.running&&d.hasLog);
 control('clear',!d.running&&d.hasLog&&d.storageOk);
};
const request=async(url,options={})=>{
 const controller=new AbortController();const timer=setTimeout(()=>controller.abort(),6000);
 try{return await fetch(url,{...options,signal:controller.signal,cache:'no-store'}).then(async r=>{const body=await r.text();if(!r.ok)throw new Error(body);return body;});}finally{clearTimeout(timer);}
};
const refresh=async()=>{
 if(polling)return;
 polling=true;
 try{render(JSON.parse(await request('/data')));}catch(e){disableAll();document.body.classList.add('stale');banner('Disconnected','Reconnect to Biochar_Kiln. Logging may still be running.','error');}finally{polling=false;}
};
const command=async(path,body='')=>{
 if(busy||action)return;busy=action=true;disableAll();$('message').textContent='Working…';
 try{$('message').textContent=await request(path,{method:'POST',headers:{'Content-Type':'application/x-www-form-urlencoded'},body});}
 catch(e){$('message').textContent=e.name==='AbortError'?'No response. Check status before retrying; the action may have completed.':e.message;}
 finally{busy=action=false;await refresh();}
};
$('start').onclick=()=>command('/start','epoch='+Math.floor(Date.now()/1000));
$('stop').onclick=()=>command('/stop');
$('quench').onclick=()=>{if(confirm('End layering? Alerts and biomass marks will stop; temperature logging continues.'))command('/quench');};
$('biomass').onclick=()=>command('/biomass');
$('acknowledge').onclick=()=>command('/acknowledge');
$('clear').onclick=()=>{if(confirm('Delete the saved CSV? Download it first if you want to keep it.'))command('/clear');};
$('download').onclick=()=>{location.href='/download';};
refresh();setInterval(refresh,1000);
</script></body></html>
)HTML";
#endif


// Same ESP32/MAX6675 wiring as the original sketch. No added hardware.
#define SCK_PIN 18
#define SO_PIN 19
#define CS1_PIN 5
#define CS2_PIN 16
#define CS3_PIN 17
MAX6675 probe1(SCK_PIN, CS1_PIN, SO_PIN);
MAX6675 probe2(SCK_PIN, CS2_PIN, SO_PIN);
MAX6675 probe3(SCK_PIN, CS3_PIN, SO_PIN);
const char *ssid = "Biochar_Kiln";
const char *password = "12345678";
const char *logPath = "/biochar_rule_log.csv"; // Does not overwrite the old logger's file.
const uint32_t SAMPLE_MS = 1000;
WebServer server(80);
ThermalRule rule;
ThermalRule::Result decision;
bool fsReady = false, running = false, layering = false, alertPending = false;
bool haveReading = false, tc1Fault = false, gapDetected = false;
uint32_t startMs = 0, lastSampleMs = 0, sampledAtMs = 0, startEpoch = 0;
uint32_t samples = 0, additions = 0, alerts = 0, lastAlertElapsed = 0;
float temp1 = NAN, temp2 = NAN, temp3 = NAN;
String storageError;

bool validTemperature(float t) { return isfinite(t) && t >= 0 && t <= 1023.75f; }
String numberOrNull(float n, int places = 2) {
  return isfinite(n) ? String(n, places) : String("null");
}
const char *phase() { return !running ? "STOPPED" : (layering ? "LAYERING" : "QUENCHING"); }
void csvNumber(File &file, float n, int places = 2) {
  if (isfinite(n)) file.print(n, places); // Invalid or unavailable values are blank, never fake zeroes.
}
void storageFailed() {
  storageError = "CSV write failed. Test stopped. Download available data and check storage.";
  running = layering = alertPending = false;
}
bool logRow(const char *event, uint32_t now) {
  File f = LittleFS.open(logPath, FILE_APPEND);
  if (!f) { storageFailed(); return false; }
  time_t utc = (time_t)startEpoch + (uint32_t)(now - startMs) / 1000;
  struct tm calendar;
  gmtime_r(&utc, &calendar);
  char stamp[24];
  strftime(stamp, sizeof(stamp), "%Y-%m-%dT%H:%M:%SZ", &calendar);
  f.print(stamp); f.print(','); f.print((uint32_t)(now - startMs)); f.print(',');
  if (haveReading) f.print((uint32_t)(sampledAtMs - startMs));
  f.print(','); csvNumber(f, temp1); f.print(','); csvNumber(f, temp2);
  f.print(','); csvNumber(f, temp3); f.print(','); csvNumber(f, decision.smoothed);
  f.print(','); csvNumber(f, decision.peakUsed); f.print(','); csvNumber(f, decision.decline * 100, 4);
  f.print(','); csvNumber(f, rule.runningPeak());
  f.print(','); f.print(rule.remainingMs(now)); f.print(','); f.print(phase());
  f.print(','); f.print(alerts); f.print(','); f.print(additions);
  f.print(','); f.print(tc1Fault ? 1 : 0); f.print(','); f.print(gapDetected ? 1 : 0);
  f.print(','); f.println(event);
  f.flush();
  bool ok = !f.getWriteError();
  f.close();
  if (!ok) storageFailed();
  return ok;
}
void sampleTemperatures(uint32_t now) {
  temp1 = probe1.readCelsius(); temp2 = probe2.readCelsius(); temp3 = probe3.readCelsius();
  if (!validTemperature(temp1)) temp1 = NAN;
  if (!validTemperature(temp2)) temp2 = NAN;
  if (!validTemperature(temp3)) temp3 = NAN;
  gapDetected = haveReading && (uint32_t)(now - sampledAtMs) >= 2 * SAMPLE_MS;
  sampledAtMs = now;
  haveReading = true;
  tc1Fault = !isfinite(temp1);
  if (!running) return;
  // Never invent catch-up samples after a blocked loop/download.
  if (gapDetected) rule.resetSignal();
  decision = rule.update(temp1, now, layering);
  if (decision.fired) {
    ++alerts;
    lastAlertElapsed = now - startMs;
    alertPending = true;
  }
  if (!logRow("SAMPLE", now)) return;
  ++samples;
  if (gapDetected && !logRow("SAMPLE_GAP", now)) return;
  if (tc1Fault && !logRow("TC1_FAULT", now)) return;
  if (decision.fired) logRow("RULE_ALERT", now);
}
void reply(int code, const String &message) { server.send(code, "text/plain", message); }
void handleStart() {
  if (running) { reply(409, "A test is already running."); return; }
  if (!fsReady) { reply(503, "Storage unavailable. Check LittleFS setup."); return; }
  if (LittleFS.exists(logPath)) {
    reply(409, "Download and clear the previous rule log before starting a new test."); return;
  }
  String value = server.arg("epoch");
  char *end;
  unsigned long epoch = strtoul(value.c_str(), &end, 10);
  if (value.length() != 10 || *end || epoch < 946684800UL || epoch > 4102444800UL) {
    reply(400, "Valid browser date and time required."); return;
  }
  File f = LittleFS.open(logPath, FILE_WRITE);
  if (!f) { reply(500, "Could not create the CSV file."); return; }
  f.println("Timestamp_UTC,Elapsed_ms,Sample_elapsed_ms,Thermocouple_1_C,Thermocouple_2_C,Thermocouple_3_C,Smoothed_TC1_C,Decision_peak_C,Decline_percent,Running_peak_after_decision_C,Cooldown_remaining_ms,Phase,Rule_alert_count,Biomass_addition_count,TC1_fault,Sample_gap,Event");
  f.flush(); bool ok = !f.getWriteError(); f.close();
  if (!ok) { reply(500, "Could not write the CSV header. Clear the incomplete log and check storage."); return; }
  rule.reset(); decision = ThermalRule::Result();
  samples = additions = alerts = lastAlertElapsed = 0;
  alertPending = haveReading = tc1Fault = gapDetected = false;
  temp1 = temp2 = temp3 = NAN;
  storageError = "";
  startEpoch = epoch;
  startMs = lastSampleMs = millis();
  running = layering = true;
  if (!logRow("TEST_STARTED", startMs)) { reply(500, storageError); return; }
  sampleTemperatures(startMs);
  reply(running ? 200 : 500, running ? "Test started. Filling the five-reading filter." : storageError);
}
void handleStop() {
  if (!running) { reply(200, "Test already stopped."); return; }
  running = layering = alertPending = false;
  if (!logRow("TEST_STOPPED", millis())) { reply(500, storageError); return; }
  reply(200, "Test stopped. The CSV is ready to download.");
}
void handleQuench() {
  if (!running || !layering) { reply(409, "No active layering phase."); return; }
  layering = alertPending = false;
  if (!logRow("LAYERING_ENDED_QUENCH_STARTED", millis())) { reply(500, storageError); return; }
  reply(200, "Layering ended. Alerts disabled; temperature logging continues.");
}
void handleBiomass() {
  if (!running || !layering) { reply(409, "Biomass additions can only be marked during layering."); return; }
  ++additions;
  // Manual marks dismiss the display only; they never reset peak/filter/cooldown.
  alertPending = false;
  if (!logRow("BIOMASS_ADDED", millis())) { reply(500, storageError); return; }
  reply(200, "Biomass addition recorded.");
}
void handleAcknowledge() {
  if (!running || !alertPending) { reply(409, "No pending alert."); return; }
  alertPending = false;
  if (!logRow("ALERT_ACKNOWLEDGED", millis())) { reply(500, storageError); return; }
  reply(200, "Alert dismissed. No biomass addition recorded.");
}
void handleDownload() {
  // ESP32 WebServer streaming is synchronous; a large download can interrupt sampling.
  if (running) { reply(409, "Stop the test before downloading so sampling is not interrupted."); return; }
  if (!fsReady || !LittleFS.exists(logPath)) { reply(404, "No rule CSV available."); return; }
  File f = LittleFS.open(logPath, FILE_READ);
  if (!f) { reply(500, "Could not open CSV."); return; }
  server.sendHeader("Content-Disposition", "attachment; filename=Biochar_Rule_Log.csv");
  server.streamFile(f, "text/csv"); f.close();
}
void handleClear() {
  if (running) { reply(409, "Stop the test before clearing the log."); return; }
  if (!fsReady) { reply(503, "Storage unavailable."); return; }
  if (LittleFS.exists(logPath) && !LittleFS.remove(logPath)) { reply(500, "Could not delete the rule log."); return; }
  samples = additions = alerts = 0;
  storageError = "";
  alertPending = false;
  rule.reset(); decision = ThermalRule::Result();
  reply(200, "Rule log cleared. Ready for a new test.");
}
void handleData() {
  uint32_t now = millis();
  String json; json.reserve(900);
  json = "{\"t1\":" + numberOrNull(temp1) + ",\"t2\":" + numberOrNull(temp2) + ",\"t3\":" + numberOrNull(temp3);
  json += ",\"smoothed\":" + numberOrNull(decision.smoothed);
  json += ",\"peak\":" + numberOrNull(rule.runningPeak());
  json += ",\"decline\":" + numberOrNull(decision.decline * 100);
  json += ",\"phase\":\""; json += phase(); json += "\"";
  json += ",\"running\":"; json += running ? "true" : "false";
  json += ",\"layering\":"; json += layering ? "true" : "false";
  json += ",\"ready\":"; json += decision.ready ? "true" : "false";
  json += ",\"pending\":"; json += alertPending ? "true" : "false";
  json += ",\"fault\":"; json += tc1Fault ? "true" : "false";
  json += ",\"gap\":"; json += gapDetected ? "true" : "false";
  json += ",\"fresh\":"; json += haveReading && (uint32_t)(now - sampledAtMs) < 2000 ? "true" : "false";
  json += ",\"cooldown\":" + String((rule.remainingMs(now) + 999) / 1000);
  json += ",\"samples\":" + String(samples) + ",\"additions\":" + String(additions) + ",\"alerts\":" + String(alerts);
  json += ",\"lastAlertSeconds\":" + String(lastAlertElapsed / 1000);
  json += ",\"hasLog\":"; json += fsReady && LittleFS.exists(logPath) ? "true" : "false";
  json += ",\"storageOk\":"; json += fsReady ? "true" : "false";
  json += ",\"storageError\":\"" + storageError + "\"}";
  server.sendHeader("Cache-Control", "no-store");
  server.send(200, "application/json", json);
}
void setup() {
  Serial.begin(115200);
  delay(1000);
  // Do not silently format flash or erase any previously collected data.
  fsReady = LittleFS.begin(false);
  if (!fsReady) storageError = "LittleFS unavailable. Check the board partition and filesystem setup.";
  WiFi.mode(WIFI_AP);
  if (!WiFi.softAP(ssid, password)) Serial.println("Wi-Fi access point failed");
  Serial.print("Monitor address: http://"); Serial.println(WiFi.softAPIP());
  server.on("/", HTTP_GET, []() {
    server.sendHeader("Cache-Control", "no-store");
    server.send_P(200, "text/html", WEB_PAGE);
  });
  server.on("/data", HTTP_GET, handleData);
  server.on("/start", HTTP_POST, handleStart);
  server.on("/stop", HTTP_POST, handleStop);
  server.on("/quench", HTTP_POST, handleQuench);
  server.on("/biomass", HTTP_POST, handleBiomass);
  server.on("/acknowledge", HTTP_POST, handleAcknowledge);
  server.on("/clear", HTTP_POST, handleClear);
  server.on("/download", HTTP_GET, handleDownload);
  server.begin();
  lastSampleMs = millis() - SAMPLE_MS;
}
void loop() {
  uint32_t now = millis();
  if ((uint32_t)(now - lastSampleMs) >= SAMPLE_MS) {
    lastSampleMs = now;
    sampleTemperatures(now);
  }
  server.handleClient();
}
