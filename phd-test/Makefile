# gbm_filter -- build with a C++17 compiler. No external dependencies.
#
#   make            build ./gbm_filter
#   make test       build, then run the self-test on the synthetic fixtures
#   make readme     typeset README.tex into README.pdf (needs pdflatex)
#   make clean      remove build products

CXX      ?= g++
CXXSTD   ?= -std=c++17
CXXFLAGS ?= $(CXXSTD) -O2 -Wall -Wextra -pedantic
LDFLAGS  ?=

TARGET := gbm_filter
SRC    := src/main.cpp

.PHONY: all test readme clean

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC) $(LDFLAGS)

test: $(TARGET)
	./tests/run_tests.sh

readme: README.pdf

README.pdf: README.tex
	pdflatex -interaction=nonstopmode README.tex >/dev/null

clean:
	rm -f $(TARGET) README.pdf README.aux README.log README.out
	rm -rf tests/tmp
