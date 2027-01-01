# Programs of the computer-assisted parts. x86-64, g++ 13, Linux. The flags matter: rounding upward is used throughout.
F=-O3 -march=native -ffp-contract=off -frounding-math -std=c++17 -pthread -w
all: window/vx window/vx0 window/z1 window/z2 range25/cert4 tests/tstail tests/tcirc tests/tmodel tests/tmodel_a tests/tcirc_a tests/tcircb_a
window/vx: window/vx.cpp window/*.inc
	g++ $(F) -o $@ $<
window/vx0: window/vx.cpp window/*.inc
	g++ $(F) -DEPS0 -o $@ $<
window/z1: window/z1.cpp window/*.inc
	g++ $(F) -o $@ $<
window/z2: window/z2.cpp window/*.inc
	g++ $(F) -o $@ $<
range25/cert4: range25/cert.cpp range25/pairs.inc
	g++ $(F) -o $@ $<
tests/tmodel_a: tests/tmodel.cpp window/*.inc window/vx.cpp
	g++ $(F) -Iwindow -o $@ $<
tests/tcirc_a: tests/tcirc_a.cpp window/*.inc window/vx.cpp
	g++ $(F) -Iwindow -o $@ $<
tests/tcircb_a: tests/tcircb.cpp window/*.inc window/vx.cpp
	g++ $(F) -Iwindow -o $@ $<
tests/%: tests/%.cpp window/*.inc
	g++ $(F) -DEPS0 -Iwindow -o $@ $<
