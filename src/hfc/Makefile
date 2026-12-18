# Build GEB_HFC with SCons from the repo root (one binary: ./GEB_HFC).
# Do not build a second copy under src/hfc/.

.PHONY: all clean

all:
	cd ../.. && scons GEB_HFC

clean:
	cd ../.. && scons -c GEB_HFC
	rm -f *.o GEB_HFC
