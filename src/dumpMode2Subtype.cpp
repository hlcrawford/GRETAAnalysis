/*
 * Walk an SFB mode-2 file and write one CSV row per mode-2 record whose
 * routing-header subtype equals a user-given rhSubType.
 *
 * Record layout matches GRETA.h (routingHdr, gretaIntPtMsg, intPtFit, intPt)
 * and GRETA::getMode2: the routing header is big-endian; the mode-2 payload
 * is read in native byte order, with no extra calibration.
 *
 * Energies are written in keV:
 *   filter ener[i] (int32) / 1000  -> keV, as stored in g2CrystalEvent.ener
 *   interaction-point e (float)    -> MeV in the message; * 1000 -> keV
 * Core contact is ener[36]. Segment energy is ener[seg] for that point.
 * x,y,z are the crystal-frame coordinates stored on the interaction point.
 *
 *   dumpMode2Subtype <mode2file> <rhSubType> <out.csv>
 */

#include <arpa/inet.h>
#include <sys/ioctl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr int kNumChan = 40;
constexpr int kNumSeg = 36;
constexpr int kCoreChan = 36;

struct RoutingHdr {
  uint8_t version;
  uint8_t flags;
  uint8_t type;
  uint8_t subtype;
  uint16_t length;
  uint16_t seqnum;
  int64_t timestamp;
  int64_t checksum;
};

struct IntPt {
  int16_t ir, ip, iz, seg;
  float x, y, z, e;
  float dx, dy, dz, de;
};

struct IntPtFit {
  int16_t fit_type;
  int16_t fit_flags;
  int16_t num_interactions;
  int16_t errorCode;
  float chisq;
  float norm_chisq;
  float fit_t0;
  uint32_t pad;
};

struct GretaIntPtMsg {
  uint8_t version;
  int8_t id;
  uint16_t trig_src;
  int16_t num_fits;
  uint16_t pad;
  uint64_t basisHash;
  int64_t timestamp;
  uint64_t pileup;
  int16_t t0;
  int16_t sub_t0;
  int16_t hist_corr[2][2];
  int16_t t_led_core;
  int16_t t_cfd_core;
  int16_t t_led_first;
  int16_t t_postpileup;
  int16_t t_ovfl;
  int16_t t_rst;
  int32_t ener[kNumChan];
};

static_assert(sizeof(RoutingHdr) == 24, "routingHdr layout drifted from GRETA.h");
static_assert(sizeof(GretaIntPtMsg) == 216, "gretaIntPtMsg layout drifted from GRETA.h");
static_assert(sizeof(IntPtFit) == 24, "intPtFit layout drifted from GRETA.h");
static_assert(sizeof(IntPt) == 40, "intPt layout drifted from GRETA.h");

uint64_t ntoh64(uint64_t input) {
  uint64_t rval;
  uint8_t *data = reinterpret_cast<uint8_t *>(&rval);
  data[0] = static_cast<uint8_t>(input >> 56);
  data[1] = static_cast<uint8_t>(input >> 48);
  data[2] = static_cast<uint8_t>(input >> 40);
  data[3] = static_cast<uint8_t>(input >> 32);
  data[4] = static_cast<uint8_t>(input >> 24);
  data[5] = static_cast<uint8_t>(input >> 16);
  data[6] = static_cast<uint8_t>(input >> 8);
  data[7] = static_cast<uint8_t>(input >> 0);
  return rval;
}

bool readExact(FILE *fp, void *dst, size_t n) {
  return std::fread(dst, 1, n, fp) == n;
}

uint64_t fileBytes(FILE *fp) {
  struct stat st;
  if (fstat(fileno(fp), &st) != 0 || !S_ISREG(st.st_mode) || st.st_size <= 0) return 0;
  return static_cast<uint64_t>(st.st_size);
}

// Redraw when the integer percent changes. A terminal gets an in-place bar;
// a pipe or file gets one line per percent.
void showProgress(uint64_t done, uint64_t total) {
  static int lastPct = -1;
  if (total == 0) return;
  int pct = static_cast<int>(done * 100 / total);
  if (pct > 100) pct = 100;
  if (pct == lastPct && done < total) return;
  lastPct = pct;

  if (!isatty(fileno(stderr))) {
    std::fprintf(stderr, "%3d%%\n", pct);
    return;
  }

  struct winsize ws;
  int width = 40;
  if (ioctl(fileno(stderr), TIOCGWINSZ, &ws) == 0 && ws.ws_col > 20)
    width = ws.ws_col - 20;
  const int filled = pct * width / 100;

  std::fputc('\r', stderr);
  std::fputc('[', stderr);
  for (int i = 0; i < width; ++i) {
    char c = ' ';
    if (i < filled) c = '=';
    else if (i == filled && pct < 100) c = '>';
    std::fputc(c, stderr);
  }
  std::fprintf(stderr, "] %3d%%", pct);
  std::fflush(stderr);
  if (done >= total) std::fputc('\n', stderr);
}

template <typename T>
bool take(const std::vector<unsigned char> &buf, size_t &off, T &out) {
  if (off + sizeof(T) > buf.size()) return false;
  std::memcpy(&out, buf.data() + off, sizeof(T));
  off += sizeof(T);
  return true;
}

void writeRow(FILE *out, unsigned rhSubType, double coreKeV,
              bool havePt, double ipKeV, float x, float y, float z,
              int seg, bool haveSegE, double segKeV) {
  std::fprintf(out, "%u,%.6f,", rhSubType, coreKeV);
  if (!havePt) {
    std::fprintf(out, ",,,,,\n");
    return;
  }
  std::fprintf(out, "%.6f,%.6f,%.6f,%.6f,%d,", ipKeV, x, y, z, seg);
  if (haveSegE) std::fprintf(out, "%.6f\n", segKeV);
  else std::fprintf(out, "\n");
}

bool dumpRecord(const std::vector<unsigned char> &buf, unsigned rhSubType, FILE *out) {
  GretaIntPtMsg msg;
  size_t off = 0;
  if (!take(buf, off, msg)) {
    std::fprintf(stderr, "\nmode2 payload shorter than gretaIntPtMsg (%zu bytes)\n", buf.size());
    return false;
  }
  if (msg.num_fits < 0 || msg.num_fits > 64) {
    std::fprintf(stderr, "\nimplausible num_fits=%d, skipping record\n", msg.num_fits);
    return false;
  }

  bool havePt = false;
  float bestE = 0.f;
  float bx = 0.f, by = 0.f, bz = 0.f;
  int bseg = 0;

  for (int i = 0; i < msg.num_fits; ++i) {
    IntPtFit fit;
    if (!take(buf, off, fit)) {
      std::fprintf(stderr, "\ntruncated fit block\n");
      return false;
    }
    if (fit.num_interactions < 0 || fit.num_interactions > 128) {
      std::fprintf(stderr, "\nimplausible num_interactions=%d\n", fit.num_interactions);
      return false;
    }
    for (int j = 0; j < fit.num_interactions; ++j) {
      IntPt ip;
      if (!take(buf, off, ip)) {
        std::fprintf(stderr, "\ntruncated interaction point\n");
        return false;
      }
      if (!havePt || ip.e > bestE) {
        havePt = true;
        bestE = ip.e;
        bx = ip.x;
        by = ip.y;
        bz = ip.z;
        bseg = ip.seg;
      }
    }
  }

  const double coreKeV = static_cast<double>(msg.ener[kCoreChan]) / 1000.0;
  const double ipKeV = static_cast<double>(bestE) * 1000.0;
  const bool haveSegE = havePt && bseg >= 0 && bseg < kNumSeg;
  const double segKeV = haveSegE ? static_cast<double>(msg.ener[bseg]) / 1000.0 : 0.0;
  writeRow(out, rhSubType, coreKeV, havePt, ipKeV, bx, by, bz, bseg, haveSegE, segKeV);
  return true;
}

void usage() {
  std::fprintf(stderr,
               "Usage: dumpMode2Subtype <mode2file> <rhSubType> <out.csv>\n"
               "  Writes mode-2 records whose routing subtype equals rhSubType.\n"
               "  Columns: rhSubType,coreE_keV,maxIntE_keV,x,y,z,seg,segE_keV\n");
}

}  // namespace

int main(int argc, char **argv) {
  if (argc != 4) {
    usage();
    return 1;
  }

  const std::string path = argv[1];
  char *end = nullptr;
  const long subArg = std::strtol(argv[2], &end, 10);
  if (end == argv[2] || *end != '\0' || subArg < 0 || subArg > 255) {
    std::fprintf(stderr, "rhSubType must be an integer in 0..255\n");
    return 1;
  }
  const auto want = static_cast<uint8_t>(subArg);

  FILE *in = std::fopen(path.c_str(), "rb");
  if (!in) {
    std::perror(path.c_str());
    return 1;
  }
  FILE *out = std::fopen(argv[3], "w");
  if (!out) {
    std::perror(argv[3]);
    std::fclose(in);
    return 1;
  }

  std::fprintf(out, "rhSubType,coreE_keV,maxIntE_keV,x,y,z,seg,segE_keV\n");

  const uint64_t totalBytes = fileBytes(in);
  uint64_t bytesRead = 0;
  unsigned long long nMatch = 0;
  unsigned long long nWritten = 0;
  std::vector<unsigned char> payload;

  showProgress(0, totalBytes);
  while (true) {
    RoutingHdr hdr;
    if (!readExact(in, &hdr, sizeof(hdr))) break;
    bytesRead += sizeof(hdr);

    hdr.seqnum = ntohs(hdr.seqnum);
    hdr.length = ntohs(hdr.length);
    hdr.timestamp = static_cast<int64_t>(ntoh64(static_cast<uint64_t>(hdr.timestamp)));

    payload.resize(hdr.length);
    if (hdr.length > 0 && !readExact(in, payload.data(), hdr.length)) {
      std::fprintf(stderr, "\nshort read on payload (length %u)\n", hdr.length);
      break;
    }
    bytesRead += hdr.length;
    showProgress(bytesRead, totalBytes);

    if (hdr.type != 2 || hdr.subtype != want) continue;
    ++nMatch;
    if (dumpRecord(payload, hdr.subtype, out)) ++nWritten;
  }
  if (totalBytes > 0 && bytesRead < totalBytes) std::fputc('\n', stderr);

  std::fclose(in);
  std::fclose(out);
  std::fprintf(stderr, "rhSubType %u: %llu matching mode-2 records, %llu rows written to %s\n",
               static_cast<unsigned>(want), nMatch, nWritten, argv[3]);
  return 0;
}
