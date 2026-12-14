.PHONY: clean clean_all cli

PROJ_DIR := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))

EXTENSION_NAME=immunum

# Mark the extension as C_STRUCT_UNSTABLE: DuckDB 2.x requires the _init_c_api_v2 entrypoint.
# Binaries load only in the exact TARGET_DUCKDB_VERSION, not in newer DuckDB releases.
USE_UNSTABLE_C_API=1
CAPI_VERSION=2

# Target DuckDB version. Move `@duckdb/duckdb-wasm` in test/wasm/package.json with it, to a build of
# the same DuckDB version.
TARGET_DUCKDB_VERSION=v2.0.0

all: configure debug

# Include makefiles from DuckDB
include extension-ci-tools/makefiles/c_api_extensions/base.Makefile
include extension-ci-tools/makefiles/c_api_extensions/rust.Makefile

# The cargo library is `immunum_duckdb`, since `immunum` is the immunum crate's own library name.
# The extension file is still `immunum.duckdb_extension`, named from EXTENSION_NAME.
ifeq ($(OS),Windows_NT)
	RUST_LIBNAME=immunum_duckdb.dll
	EXTENSION_LIB_FILENAME=immunum_duckdb.dll
else ifeq ($(UNAME_S),Darwin)
	EXTENSION_LIB_FILENAME=libimmunum_duckdb.dylib
else
	EXTENSION_LIB_FILENAME=libimmunum_duckdb.so
endif

# DuckDB-Wasm: the extension is a static library (`libimmunum.a`, from its own crate, `immunum_duckdb_wasm`)
# that extension-ci-tools links with emcc, so the cargo output and the file it expects are `libimmunum.a`
ifneq ($(DUCKDB_WASM_PLATFORM),)
	RUST_LIBNAME=libimmunum.a
	EXTENSION_LIB_FILENAME=libimmunum.a
	TARGET_INFO=--target $(TARGET) --package immunum_duckdb_wasm
else
	TARGET_INFO+=--package immunum_duckdb
endif
IS_EXAMPLE=

configure: venv platform extension_version

debug: build_extension_library_debug build_extension_with_metadata_debug
release: build_extension_library_release build_extension_with_metadata_release

test: test_debug
test_debug: test_extension_debug
test_release: test_extension_release

clean: clean_build clean_rust
clean_all: clean_configure clean
	rm -rf bin

#############################################
### A project-local DuckDB CLI
#############################################

# The CLI of TARGET_DUCKDB_VERSION in ./bin, the only version the extension loads in, so it can be
# tried without replacing a DuckDB on the PATH: `./bin/duckdb -unsigned`
CLI_PLATFORM=$(if $(filter Darwin,$(UNAME_S)),osx-universal,linux-$(if $(filter aarch64 arm64,$(shell uname -m)),arm64,amd64))

cli: bin/duckdb

bin/duckdb:
	mkdir -p bin
	curl -fsSL https://github.com/duckdb/duckdb/releases/download/$(TARGET_DUCKDB_VERSION)/duckdb-cli-$(CLI_PLATFORM).tar.gz | tar -xz -C bin duckdb
	./bin/duckdb --version
