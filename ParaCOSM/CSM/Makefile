# CMake owns the source list, compiler detection and link flags.
BUILD ?= build
BUILD_TYPE ?= Release
CMAKE ?= cmake

.PHONY: all configure csm check clean
all: csm

configure:
	$(CMAKE) -S . -B "$(BUILD)" -DCMAKE_BUILD_TYPE=$(BUILD_TYPE) $(CMAKE_ARGS)

csm: configure
	+$(CMAKE) --build "$(BUILD)" --target csm
	@# Keep the original Makefile entry point for local scripts.
	@cd "$(BUILD)" && if [ ! -e csm ] || [ -L csm ]; then ln -sfn bin/csm csm; fi

check: configure
	+$(CMAKE) --build "$(BUILD)" --target check-safe-update

clean:
	@if [ -f "$(BUILD)/CMakeCache.txt" ]; then $(CMAKE) --build "$(BUILD)" --target clean; fi
	@if [ -L "$(BUILD)/csm" ]; then rm "$(BUILD)/csm"; fi
