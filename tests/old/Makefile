MAPLE_BIN ?= maple

FILE ?= to_discuss.mpl
QUIET_MODE ?= -q
# Use HEURISTIC=-DUSE_REALCERTIFY to select the alternate heuristic.
HEURISTIC ?= -D USE_BOUNDS
OUTPUT ?= output.txt

.PHONY: all clean

all:
	$(MAPLE_BIN) "$(FILE)" $(QUIET_MODE) $(HEURISTIC) > "$(OUTPUT)"

clean:
	rm -f -- "$(OUTPUT)"
