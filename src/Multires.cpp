/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Multires.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Supports multi-resolution calibration across model configurations.

********************************************************************************/


#include "Drm.h"


//------------------------------------------------------------------
Multires::Multires(GlobalConfig *gconfig){
	printf("Constructor in Multires class called. \n");

	this->gconfig = gconfig;
	cout << "systemname = " << gconfig->systemname << endl;
	cout << "multires_calibration = " << gconfig->multires_calibration << endl;
	cout << "multires_cellfolder = " << gconfig->multires_cellfolder << endl;

	gconfig->DiagnoseAndPrepare();

	gc2K = new GlobalConfig();
	gc2K->globalfile = gconfig->globalfile;
	gc2K->readGlobalFile();
	gc2K->gridcellfile = gc2K->multires_cellfolder + gc2K->systemname + "_cell_data_2k.txt";
	gc2K->DiagnoseAndPrepare();
	
	gc5K = 	new GlobalConfig();
	gc5K->globalfile   = gconfig->globalfile;
	gc5K->readGlobalFile();
	gc5K->gridcellfile = gc5K->multires_cellfolder + gc5K->systemname + "_cell_data_5k.txt";
	gc5K->DiagnoseAndPrepare();

	gc10K = 	new GlobalConfig();
	gc10K->globalfile   = gconfig->globalfile;
	gc10K->readGlobalFile();
	gc10K->gridcellfile = gc10K->multires_cellfolder + gc10K->systemname + "_cell_data_10k.txt";
	gc10K->DiagnoseAndPrepare();
	
	metdata = new MetData(gconfig);
	metdata->readMetData();

    try {
		catch1k = new Catchment(gconfig, 0);
		catch2k = new Catchment(gc2K, 0);
		catch5k = new Catchment(gc5K, 0);
		catch10k = new Catchment(gc10K, 0);
    } catch(std::bad_alloc& exc) {
        printf("Error: Memory allocation failed. \n"); 
	    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }


	// It is easyer and more flexible to use a vector to store the catchments.
	catchlist.push_back(catch1k);
	catchlist.push_back(catch2k);
	catchlist.push_back(catch5k);
	catchlist.push_back(catch10k);

    for (size_t i = 0; i < catchlist.size(); ++i) {
        catchlist[i]->ReadGridCellFile();
		catchlist[i]->CalcCatchmentCenter();
		catchlist[i]->SelectMetData(metdata);

		catchlist[i]->InitGridCells();
		if(gconfig->existStartStateFile) {
			catchlist[i]->ReadStartStateFile();
		}

		// Same observed runoff for all catchments 
		catchlist[i]->ReadObservedRunoff(gconfig->obs_runoff_filename);
		catchlist[i]->Simulate();
		catchlist[i]->PrepareObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		catchlist[i]->FindObsQpercentile(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration, 10.0);
		catchlist[i]->CalcObjectiveFunctions(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		// catchlist[i]->PrintObjectiveFunctions();
		double nse = catchlist[i]->CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		cout << "NSE = " << nse << endl;
    }

    for (size_t i = 0; i < catchlist.size(); ++i) {
		catchlist[i]->Simulate();
		double nse = catchlist[i]->CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		cout << "NSE = " << nse << endl;
    }

	//GlobalConfig *gc2K;
	//GlobalConfig *gc5K;
	//GlobalConfig *gc10K;

	mode = new Mode(gc2K, metdata);
	mode->Calibrate();

	catch1k->SetParametersFromCatchment(mode->catchments[0]);
	catch2k->SetParametersFromCatchment(mode->catchments[0]);
	catch5k->SetParametersFromCatchment(mode->catchments[0]);
	catch10k->SetParametersFromCatchment(mode->catchments[0]);

	for (size_t i = 0; i < catchlist.size(); ++i) {
		catchlist[i]->Simulate();
		double nse = catchlist[i]->CalcOneObjectiveFunction(gconfig->str_startdate_calibration, gconfig->str_enddate_calibration);
		cout << "NSE = " << nse << endl;
	}

	delete mode;

	exit(0);


};
//------------------------------------------------------------------



//------------------------------------------------------------------
Multires::~Multires() {
	printf("Destructor in Multires class called. \n");

	delete metdata;
	gconfig = NULL;
	delete gc2K;
	delete gc5K;
	delete gc10K;

};
//------------------------------------------------------------------

void Multires::CalibrateMultires() {


	cout << "Starting multiresolution calibration. " << endl;


};
//------------------------------------------------------------------