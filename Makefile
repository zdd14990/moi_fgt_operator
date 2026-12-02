# Cross-platform GNU Makefile for moi_fgt_operator (macOS, Windows, Linux)
# Zero external dependencies: requires only GNU Fortran (gfortran) and ar.

ifeq ($(OS),Windows_NT)
  EXE := .exe
  LDFLAGS_PLATFORM := -Wl,--stack,67108864
  MOI_TOOLCHAIN ?= C:/msys64/ucrt64/bin
  ifneq ($(findstring ;,$(PATH)),)
    SHELL := cmd.exe
    ifneq ($(wildcard $(MOI_TOOLCHAIN)/gfortran.exe),)
      export PATH := $(subst /,\,$(MOI_TOOLCHAIN));$(PATH)
    endif
    MKDIR_P = if not exist "$(subst /,\,$(1))" mkdir "$(subst /,\,$(1))"
    RM_RF   = if exist "$(subst /,\,$(1))" rmdir /s /q "$(subst /,\,$(1))"
    DEVNULL := NUL
    RUN_EXE = "$(subst /,\,$(1))"
  else
    ifneq ($(wildcard $(MOI_TOOLCHAIN)/gfortran.exe),)
      export PATH := $(MOI_TOOLCHAIN):$(PATH)
    endif
    MKDIR_P = mkdir -p "$(1)"
    RM_RF   = rm -rf "$(1)"
    DEVNULL := /dev/null
    RUN_EXE = ./$(1)
  endif
else
  UNAME_S := $(shell uname -s)
  EXE :=
  MKDIR_P = mkdir -p "$(1)"
  RM_RF   = rm -rf "$(1)"
  DEVNULL := /dev/null
  RUN_EXE = ./$(1)
  ifeq ($(UNAME_S),Darwin)
    LDFLAGS_PLATFORM := -Wl,-stack_size,0x2000000
    ifeq ($(shell command -v gfortran 2>/dev/null),)
      ifneq ($(wildcard /opt/homebrew/bin/gfortran),)
        export PATH := /opt/homebrew/bin:$(PATH)
      else
        ifneq ($(wildcard /usr/local/bin/gfortran),)
          export PATH := /usr/local/bin:$(PATH)
        endif
      endif
    endif
  else
    LDFLAGS_PLATFORM :=
  endif
endif

ifeq ($(origin FC),default)
  FC := gfortran
endif
ifeq ($(origin AR),default)
  AR := ar
endif

BUILD_DIR := build
OBJ_DIR   := $(BUILD_DIR)/obj
CHK_DIR   := $(BUILD_DIR)/obj_check

FFLAGS_F77   := -O2 -std=legacy -fallow-argument-mismatch -w -ffixed-line-length-none
FFLAGS_PLAT  := -O2
FFLAGS_MOD   := -O2 -std=f2018 -Wall -Wextra -Wno-unused-dummy-argument -fcheck=bounds -fbacktrace
FFLAGS_CHECK := -O0 -g -std=f2018 -Wall -Wextra -Wno-unused-dummy-argument -fcheck=all -fbacktrace
LDFLAGS      := $(LDFLAGS_PLATFORM)

FGT_BFGT_SRCS := \
	vendor/fgt/src/bfgt/bfgt_local.f \
	vendor/fgt/src/bfgt/bfgt_pwrouts.f \
	vendor/fgt/src/bfgt/bfgt_volrouts.f \
	vendor/fgt/src/bfgt/boxfgt.f \
	vendor/fgt/src/bfgt/boxfgt_target.f

FGT_COMMON_SRCS := \
	vendor/fgt/src/common/besseljs3d.f \
	vendor/fgt/src/common/chebexps.f \
	vendor/fgt/src/common/cumsum.f \
	vendor/fgt/src/common/fgtterms.f \
	vendor/fgt/src/common/fmmcommon2d.f \
	vendor/fgt/src/common/lapack_f77.f \
	vendor/fgt/src/common/legeexps.f \
	vendor/fgt/src/common/polytens.f \
	vendor/fgt/src/common/prini_new.f \
	vendor/fgt/src/common/pts_tree_nd.f \
	vendor/fgt/src/common/tensor_prod_routs_nd.f \
	vendor/fgt/src/common/tree_data_routs_nd.f \
	vendor/fgt/src/common/tree_routs_nd.f \
	vendor/fgt/src/common/tree_vol_coeffs_nd.f \
	vendor/fgt/src/common/voltab2d.f \
	vendor/fgt/src/common/voltab3d.f

PLAT_SRCS := \
	vendor/platform/blas_bridge.f90 \
	vendor/platform/moi_trace.f90

VENDOR_OBJS := \
	$(patsubst vendor/fgt/src/bfgt/%.f,$(OBJ_DIR)/%.o,$(FGT_BFGT_SRCS)) \
	$(patsubst vendor/fgt/src/common/%.f,$(OBJ_DIR)/%.o,$(FGT_COMMON_SRCS)) \
	$(patsubst vendor/platform/%.f90,$(OBJ_DIR)/%.o,$(PLAT_SRCS))

MOD_OBJS := \
	$(OBJ_DIR)/moi_cheb.o \
	$(OBJ_DIR)/moi_tree.o \
	$(OBJ_DIR)/moi_map.o \
	$(OBJ_DIR)/moi_heat.o \
	$(OBJ_DIR)/moi_outer_probe.o \
	$(OBJ_DIR)/moi_adaptive.o \
	$(OBJ_DIR)/moi_native.o

MOD_CHK_OBJS := $(patsubst $(OBJ_DIR)/%.o,$(CHK_DIR)/%.o,$(MOD_OBJS))

LIB_HEAT := $(BUILD_DIR)/libmoi_heat.a

DRIVERS := \
	$(BUILD_DIR)/adaptive$(EXE) \
	$(BUILD_DIR)/adaptive_chain$(EXE) \
	$(BUILD_DIR)/adversarial_stress$(EXE) \
	$(BUILD_DIR)/driver$(EXE) \
	$(BUILD_DIR)/native$(EXE) \
	$(BUILD_DIR)/native_chain$(EXE)

STRESS_CHK := $(BUILD_DIR)/adversarial_stress_check$(EXE)
CHAIN_CHK  := $(BUILD_DIR)/adaptive_chain_check$(EXE)

.PHONY: all lib drivers test check clean help

all: $(LIB_HEAT) $(DRIVERS)

lib: $(LIB_HEAT)

drivers: $(DRIVERS)

$(BUILD_DIR):
	@$(call MKDIR_P,$@)

$(OBJ_DIR): | $(BUILD_DIR)
	@$(call MKDIR_P,$@)

$(CHK_DIR): | $(BUILD_DIR)
	@$(call MKDIR_P,$@)

# Vendor FGT & self-contained reference BLAS/LAPACK objects
$(OBJ_DIR)/%.o: vendor/fgt/src/bfgt/%.f | $(OBJ_DIR)
	$(FC) $(FFLAGS_F77) -c $< -o $@

$(OBJ_DIR)/%.o: vendor/fgt/src/common/%.f | $(OBJ_DIR)
	$(FC) $(FFLAGS_F77) -c $< -o $@

$(OBJ_DIR)/%.o: vendor/platform/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS_PLAT) -J$(OBJ_DIR) -c $< -o $@

# Optimized Fortran 2018 operator modules (explicit DAG for parallel make -j)
$(OBJ_DIR)/%.o: src/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) -J$(OBJ_DIR) -c $< -o $@

$(OBJ_DIR)/moi_tree.o:        $(OBJ_DIR)/moi_cheb.o
$(OBJ_DIR)/moi_map.o:         $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o
$(OBJ_DIR)/moi_heat.o:        $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/moi_map.o
$(OBJ_DIR)/moi_outer_probe.o: $(OBJ_DIR)/moi_cheb.o $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/moi_map.o $(OBJ_DIR)/moi_heat.o
$(OBJ_DIR)/moi_adaptive.o:    $(OBJ_DIR)/moi_tree.o $(OBJ_DIR)/moi_map.o $(OBJ_DIR)/moi_heat.o
$(OBJ_DIR)/moi_native.o:      $(OBJ_DIR)/moi_heat.o $(OBJ_DIR)/moi_adaptive.o

# Static library archive
$(LIB_HEAT): $(MOD_OBJS) $(VENDOR_OBJS) | $(BUILD_DIR)
	@$(call RM_RF,$@)
	$(AR) rcs $@ $(MOD_OBJS) $(VENDOR_OBJS)

# Test & benchmark driver executables
$(BUILD_DIR)/adaptive$(EXE): tests/adaptive_driver.f90 $(LIB_HEAT)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) $< $(LIB_HEAT) $(LDFLAGS) -o $@

$(BUILD_DIR)/adaptive_chain$(EXE): tests/adaptive_chain.f90 $(LIB_HEAT)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) $< $(LIB_HEAT) $(LDFLAGS) -o $@

$(BUILD_DIR)/adversarial_stress$(EXE): tests/adversarial_stress.f90 $(LIB_HEAT)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) $< $(LIB_HEAT) $(LDFLAGS) -o $@

$(BUILD_DIR)/driver$(EXE): tests/driver.f90 $(LIB_HEAT)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) $< $(LIB_HEAT) $(LDFLAGS) -o $@

$(BUILD_DIR)/native$(EXE): tests/native_driver.f90 $(LIB_HEAT)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) $< $(LIB_HEAT) $(LDFLAGS) -o $@

$(BUILD_DIR)/native_chain$(EXE): tests/native_chain.f90 $(LIB_HEAT)
	$(FC) $(FFLAGS_MOD) -I$(OBJ_DIR) $< $(LIB_HEAT) $(LDFLAGS) -o $@

# Strict runtime-checked (-O0 -g -fcheck=all) objects and drivers
$(CHK_DIR)/%.o: src/%.f90 | $(CHK_DIR)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) -J$(CHK_DIR) -c $< -o $@

$(CHK_DIR)/moi_tree.o:        $(CHK_DIR)/moi_cheb.o
$(CHK_DIR)/moi_map.o:         $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o
$(CHK_DIR)/moi_heat.o:        $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o $(CHK_DIR)/moi_map.o
$(CHK_DIR)/moi_outer_probe.o: $(CHK_DIR)/moi_cheb.o $(CHK_DIR)/moi_tree.o $(CHK_DIR)/moi_map.o $(CHK_DIR)/moi_heat.o
$(CHK_DIR)/moi_adaptive.o:    $(CHK_DIR)/moi_tree.o $(CHK_DIR)/moi_map.o $(CHK_DIR)/moi_heat.o
$(CHK_DIR)/moi_native.o:      $(CHK_DIR)/moi_heat.o $(CHK_DIR)/moi_adaptive.o

$(STRESS_CHK): tests/adversarial_stress.f90 $(MOD_CHK_OBJS) $(VENDOR_OBJS)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) $< $(MOD_CHK_OBJS) $(VENDOR_OBJS) $(LDFLAGS) -o $@

$(CHAIN_CHK): tests/adaptive_chain.f90 $(MOD_CHK_OBJS) $(VENDOR_OBJS)
	$(FC) $(FFLAGS_CHECK) -I$(CHK_DIR) $< $(MOD_CHK_OBJS) $(VENDOR_OBJS) $(LDFLAGS) -o $@

test: all
	$(call RUN_EXE,$(BUILD_DIR)/adversarial_stress$(EXE))
	$(call RUN_EXE,$(BUILD_DIR)/adaptive_chain$(EXE)) 3 1.0e-8 3 > $(DEVNULL)
	$(call RUN_EXE,$(BUILD_DIR)/driver$(EXE))

check: $(STRESS_CHK) $(CHAIN_CHK)
	$(call RUN_EXE,$(STRESS_CHK))
	$(call RUN_EXE,$(CHAIN_CHK)) 3 1.0e-8 3 > $(DEVNULL)

clean:
	@$(call RM_RF,$(BUILD_DIR))
	@$(call RM_RF,results)

help:
	@echo Targets:
	@echo   make          - Build static library build/libmoi_heat.a and all drivers
	@echo   make test     - Run adversarial stress, contract chain, and regression suites
	@echo   make check    - Build and run strict -O0 -g -fcheck=all verification
	@echo   make clean    - Remove build/ and results/ directories
	@echo Variables: FC=gfortran AR=ar MOI_TOOLCHAIN=C:/msys64/ucrt64/bin
