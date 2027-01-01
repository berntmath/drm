# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     Makefile
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Builds the DRM executable and provides project test targets.
#
# ********************************************************************************/

#### CC   = g++ -std=c++17 -pthread
CC   = g++ -pthread

OBJ  = drm.o gridcell.o globalconfig.o line.o station.o xtime.o snowpack.o\
		regioncal.o reservoir.o metdata.o catchment.o globalparameters.o \
		timeseries.o rng.o param.o calibration.o mode.o landcoverclass.o lake.o \
		openandforest.o lowerzone.o quantilemapper.o memorychecker.o multires.o adjoint.o lbfgs.o snow2l.o


LINKOBJ = $(OBJ)
INCS =  -I.
BIN  = drm.exe
LIB = libdrm.so


# Use this one when compiling for library also 
CFLAGS = $(INCS) -Wall -O3 -march=native -fPIC
#CFLAGS = $(INCS) -Wall -pg -fPIC -g 
#CFLAGS = $(INCS) -Wall -g

RM = /bin/rm -f
.PHONY: all all-before all-after clean clean-custom test-config test-snow test-calibration test-state test-radiation
all: all-before $(BIN) $(LIB)  all-after
clean:
	$(RM) $(OBJ) globalconfig_test snowpack_test calibration_test state_test radiation_test *.core *.stackdump *.exe *.so
all-clean: clean
	$(RM) $(BIN) $(BIN).exe

test-config: globalconfig.o line.o xtime.o
	$(CC) $(CFLAGS) tests/globalconfig_test.cpp globalconfig.o line.o xtime.o -o globalconfig_test
	./globalconfig_test

test-snow: snowpack.o globalconfig.o line.o xtime.o
	$(CC) $(CFLAGS) tests/snowpack_test.cpp snowpack.o globalconfig.o line.o xtime.o -o snowpack_test
	./snowpack_test

test-calibration: $(filter-out drm.o,$(OBJ))
	$(CC) $(CFLAGS) tests/calibration_test.cpp $(filter-out drm.o,$(OBJ)) -o calibration_test
	./calibration_test

test-state: $(filter-out drm.o,$(OBJ))
	$(CC) $(CFLAGS) tests/state_test.cpp $(filter-out drm.o,$(OBJ)) -o state_test
	./state_test

test-radiation: $(filter-out drm.o,$(OBJ))
	$(CC) $(CFLAGS) tests/radiation_test.cpp $(filter-out drm.o,$(OBJ)) -o radiation_test
	./radiation_test

# This makes the drm.exe file
$(BIN): $(OBJ)
	$(CC) $(LINKOBJ) -o $(BIN) $(CFLAGS) 

# This makes the dbdrm.so library file
$(LIB): $(OBJ)
	$(CC) -shared -o $(LIB) $(OBJ)

drm.o: Drm.cpp Drm.h Matrix.h
	$(CC) $(CFLAGS) -c Drm.cpp -o drm.o 

gridcell.o: GridCell.cpp Drm.h
	$(CC) $(CFLAGS) -c GridCell.cpp -o gridcell.o 

lake.o: lake.cpp Drm.h
	$(CC) $(CFLAGS) -c lake.cpp -o lake.o 

lowerzone.o: lowerzone.cpp Drm.h
	$(CC) $(CFLAGS) -c lowerzone.cpp -o lowerzone.o 

quantilemapper.o: quantilemapper.cpp Drm.h
	$(CC) $(CFLAGS) -c quantilemapper.cpp -o quantilemapper.o

openandforest.o: openandforest.cpp Drm.h
	$(CC) $(CFLAGS) -c openandforest.cpp -o openandforest.o

reservoir.o: reservoir.cpp Drm.h
	$(CC) $(CFLAGS) -c reservoir.cpp -o reservoir.o

landcoverclass.o: LandCoverClass.cpp Drm.h
	$(CC) $(CFLAGS) -c LandCoverClass.cpp -o landcoverclass.o

regioncal.o: regioncal.cpp Drm.h
	$(CC) $(CFLAGS) -c regioncal.cpp -o regioncal.o

line.o: Line.cpp Drm.h
	$(CC) $(CFLAGS) -c Line.cpp -o line.o

globalconfig.o: GlobalConfig.cpp Drm.h
	$(CC) $(CFLAGS) -c GlobalConfig.cpp -o globalconfig.o 

globalparameters.o: GlobalParameters.cpp Drm.h
	$(CC) $(CFLAGS) -c GlobalParameters.cpp -o globalparameters.o

station.o: Station.cpp Drm.h
	$(CC) $(CFLAGS) -c Station.cpp -o station.o

xtime.o: Xtime.cpp Drm.h
	$(CC) $(CFLAGS) -c Xtime.cpp -o xtime.o
	
metdata.o: MetData.cpp Drm.h
	$(CC) $(CFLAGS) -c MetData.cpp -o metdata.o

catchment.o: Catchment.cpp Drm.h Matrix.h
	$(CC) $(CFLAGS) -c Catchment.cpp -o catchment.o 

timeseries.o: TimeSeries.cpp Drm.h
	$(CC) $(CFLAGS) -c TimeSeries.cpp -o timeseries.o 

rng.o: RNG.cpp Drm.h
	$(CC) $(CFLAGS) -c RNG.cpp -o rng.o

param.o: Param.cpp Drm.h
	$(CC) $(CFLAGS) -c Param.cpp -o param.o

calibration.o: Calibration.cpp Drm.h sobol_directions.h
	$(CC) $(CFLAGS) -c Calibration.cpp -o calibration.o

mode.o: Mode.cpp Drm.h Matrix.h
	$(CC) $(CFLAGS) -c Mode.cpp -o mode.o

memorychecker.o: memorychecker.cpp Drm.h
	$(CC) $(CFLAGS) -c memorychecker.cpp -o memorychecker.o

multires.o: Multires.cpp Drm.h
	$(CC) $(CFLAGS) -c Multires.cpp -o multires.o

adjoint.o: Adjoint.cpp Drm.h
	$(CC) $(CFLAGS) -c Adjoint.cpp -o adjoint.o

lbfgs.o: Lbfgs.cpp Drm.h
	$(CC) $(CFLAGS) -c Lbfgs.cpp -o lbfgs.o

snow2l.o: snow2l.cpp Drm.h
	$(CC) $(CFLAGS) -c snow2l.cpp -o snow2l.o

snowpack.o: snowpack.cpp Drm.h
	$(CC) $(CFLAGS) -c snowpack.cpp -o snowpack.o
	


