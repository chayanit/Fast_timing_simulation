#pragma once
#include <atomic>
#include <chrono>
#include <mutex>
#include <string>
#include <iostream>
#include <cstdio>

#if defined(__unix__) || defined(__APPLE__)
#  include <unistd.h>
#endif

// Thread-safe progress bar for batch runs: events done, rate and ETA.
namespace SipmProgress {

inline std::atomic<long> gDone{0};
inline std::atomic<long> gTotal{0};
inline std::atomic<bool> gStarted{false};
inline std::chrono::steady_clock::time_point gStart;
inline std::mutex gPrintMutex;

// True if stdout is a terminal (then the bar redraws on one line).
inline bool IsTTY()
{
#if defined(__unix__) || defined(__APPLE__)
  static const bool t = ::isatty(fileno(stdout));
  return t;
#else
  return true;
#endif
}

// Seconds as hh:mm:ss.
inline std::string FmtHMS(double seconds)
{
  if (seconds < 0. || seconds > 1.0e7) return "--:--:--";
  long t = static_cast<long>(seconds + 0.5);
  long h = t / 3600, m = (t % 3600) / 60, s = t % 60;
  auto pad2 = [](long v) {
    std::string x = std::to_string(v);
    return x.size() < 2 ? "0" + x : x;
  };
  return pad2(h) + ":" + pad2(m) + ":" + pad2(s);
}

// Starts the bar for a run of `total` events.
inline void Begin(long total)
{
  gTotal.store(total);
  gDone.store(0);
  gStart = std::chrono::steady_clock::now();
  gStarted.store(true);
}

// Counts one finished event; redraws about 200 times per run.
inline void Tick()
{
  if (!gStarted.load()) return;
  const long total = gTotal.load();
  if (total <= 0) return;

  const long done = gDone.fetch_add(1) + 1;

  const long step = (total > 200) ? total / 200 : 1;
  if (done % step != 0 && done != total) return;

  const double frac    = static_cast<double>(done) / static_cast<double>(total);
  const double elapsed = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - gStart).count();
  const double eta  = (frac > 0.) ? elapsed * (1.0 - frac) / frac : 0.;
  const double rate = (elapsed > 0.) ? done / elapsed : 0.;

  const int width  = 40;
  const int filled = static_cast<int>(frac * width + 0.5);

  std::string bar;
  bar.reserve(width);
  for (int i = 0; i < width; ++i) bar += (i < filled ? '#' : '-');

  char line[256];
  std::snprintf(line, sizeof(line),
                "[%s] %3d%%  %ld/%ld  %d evt/s  ETA %s    ",
                bar.c_str(),
                static_cast<int>(frac * 100.0 + 0.5),
                done, total,
                static_cast<int>(rate + 0.5),
                FmtHMS(eta).c_str());

  std::lock_guard<std::mutex> lock(gPrintMutex);
  if (IsTTY())
    std::cout << '\r' << line << std::flush;
  else
    std::cout << line << '\n';
}

// Ends the bar at the end of the run.
inline void End()
{
  if (!gStarted.load()) return;
  std::lock_guard<std::mutex> lock(gPrintMutex);
  if (IsTTY()) std::cout << std::endl;
  gStarted.store(false);
}

}