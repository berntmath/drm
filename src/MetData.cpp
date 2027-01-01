/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     MetData.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Loads meteorological observations and prepares station data for simulations.

********************************************************************************/

#include "Drm.h"


//------------------------------------------------------------------
MetData::MetData() {
	mem_flag = 0;
	gconfig = nullptr;
};
//------------------------------------------------------------------
MetData::MetData(GlobalConfig *gconfig) {

	this->gconfig       = gconfig;
	this->nr_prcp_stats = gconfig->n_total_prcp_metstations;
	this->nr_tavg_stats = gconfig->n_total_airt_metstations;
	
	this->nr_shortrad_stats = gconfig->n_total_shortrad_metstations;
	this->nr_rh_stats       = gconfig->n_total_rh_metstations;
	this->nr_wind_stats     = gconfig->n_total_wind_metstations;

	this->stps          = gconfig->stps;
	this->dt            = gconfig->dt;

	setStartDate(gconfig->startdate);
	setEndDate(gconfig->enddate);

    prcpstats = new Station*[this->nr_prcp_stats];
	for(size_t s = 0; s < nr_prcp_stats; s++) {
		prcpstats[s] = new Station();
	}

	tavgstats = new Station*[this->nr_tavg_stats];
	for(size_t s = 0;  s < nr_tavg_stats; s++) {
		tavgstats[s] = new Station();
	}


	shortradstats = new Station*[this->nr_shortrad_stats];
	for(size_t s = 0; s < nr_shortrad_stats; s++) {
		shortradstats[s] = new Station();
	}

	rhstats = new Station*[this->nr_rh_stats];
	for(size_t s = 0; s < nr_rh_stats; s++) {
		rhstats[s] = new Station();
	}

	windstats = new Station*[this->nr_wind_stats];
	for(size_t s = 0; s < nr_wind_stats; s++) {
		windstats[s] = new Station();
	}


	try {
		year  = new size_t[stps];
		month = new size_t[stps];
		day   = new size_t[stps];
		hour  = new size_t[stps];

	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for year, month, day\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}
	
    for(size_t t = 0; t < stps; t++) {
        year[t]  = NUM_NOT_INITIALIZED;
		month[t] = NUM_NOT_INITIALIZED;
		day[t]   = NUM_NOT_INITIALIZED;
		hour[t]  = NUM_NOT_INITIALIZED;
    }

	
    try {
		prcp     = new double *[nr_prcp_stats];
		tavg     = new double *[nr_tavg_stats];
		shortrad = new double *[nr_shortrad_stats];
		rh       = new double *[nr_rh_stats];
		wind     = new double *[nr_wind_stats];
	}
    catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}


	try {
		for(size_t s = 0; s < nr_prcp_stats; s++) {
			prcp[s]      = new double[stps];
		}
	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for PRCP\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}


	try {
		for(size_t s = 0;  s < nr_tavg_stats; s++) {
			tavg[s]      = new double[stps];
		}
	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for TAVG\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}


	try {
		for(size_t s = 0; s < nr_shortrad_stats; s++) {
			shortrad[s] = new double[stps];
		}
	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for SHORTRAD\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}


	try {
		for(size_t s = 0; s < nr_rh_stats; s++) {
			rh[s] = new double[stps];
		}
	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for RH\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}


	try {
		for(size_t s = 0; s < nr_wind_stats; s++) {
			wind[s] = new double[stps];
		}
	}
	catch(std::bad_alloc& exc) { 
		printf("Error Mem alloc failed for WIND\n"); 
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE); 
	}


    for(size_t s = 0; s<nr_prcp_stats; s++) {
        for(size_t t=0; t<stps; t++) {
            prcp[s][t] = NUM_NOT_INITIALIZED;
        }
    }
	
    for(size_t s = 0; s < nr_tavg_stats; s++) {
        for(size_t t = 0; t < stps; t++) {
            tavg[s][t] = NUM_NOT_INITIALIZED;
        }
    }

	for(size_t s = 0; s < nr_wind_stats; s++) {
        for(size_t t = 0; t < stps; t++) {
            wind[s][t] = NUM_NOT_INITIALIZED;
        }
    }
	
	for(size_t s = 0; s < nr_shortrad_stats; s++) {
        for(size_t t = 0; t < stps; t++) {
            shortrad[s][t] = NUM_NOT_INITIALIZED;
        }
    }

	for(size_t s = 0; s < nr_rh_stats; s++) {
        for(size_t t = 0; t < stps; t++) {
            rh[s][t] = NUM_NOT_INITIALIZED;
        }
    }


}
//------------------------------------------------------------------



//------------------------------------------------------------------
// Allocate memory to arrays of stations. 
int MetData::allocateMem() { return 0; }
//------------------------------------------------------------------
//------------------------------------------------------------------



//------------------------------------------------------------------
MetData::~MetData() {

	for(size_t s = 0; s < nr_prcp_stats; s++) {
		delete prcpstats[s];
	}
	delete [] prcpstats;
		
	for(size_t s = 0;  s < nr_tavg_stats; s++) {
		delete tavgstats[s];
	}
	delete [] tavgstats;


	for(size_t s = 0; s < nr_wind_stats; s++) {
		delete windstats[s];
	}
	delete [] windstats;

	for(size_t s = 0; s < nr_shortrad_stats; s++) {
		delete shortradstats[s];
	}
	delete [] shortradstats;

	for(size_t s = 0; s < nr_rh_stats; s++) {
		delete rhstats[s];
	}
	delete [] rhstats;



	delete [] year;
	delete [] month;
	delete [] day;
	delete [] hour;

	for(size_t s = 0; s < nr_prcp_stats; s++) {
		delete [] prcp[s];
	}
	delete [] prcp;

	for(size_t s = 0; s < nr_tavg_stats; s++) {
		delete [] tavg[s];
	}
	delete [] tavg;




	for(size_t s = 0; s < nr_wind_stats; s++) {
		delete [] wind[s];
	}
	delete [] wind;

	for(size_t s = 0; s < nr_shortrad_stats; s++) {
		delete [] shortrad[s];
	}
	delete [] shortrad;

	for(size_t s = 0; s < nr_rh_stats; s++) {
		delete [] rh[s];
	}
	delete [] rh;



}
//------------------------------------------------------------------



//------------------------------------------------------------------
// Set the start date of the simulation
int MetData::setStartDate(string startdate) 
{
	startxtime.setDate(startdate);
	
return 0;
}
//------------------------------------------------------------------


//------------------------------------------------------------------
int MetData::setEndDate(string enddate)
{
	endxtime.setDate(enddate);
return 0;
}
//------------------------------------------------------------------
//------------------------------------------------------------------


//------------------------------------------------------------------
//------------------------------------------------------------------
int MetData::setDt(int dt)
{
	this->dt = dt;
return 0;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
//------------------------------------------------------------------
int MetData::getDt()
{
	return dt;
}
//------------------------------------------------------------------

//------------------------------------------------------------------
//------------------------------------------------------------------
int MetData::getStps()
{
	return stps;
}
//------------------------------------------------------------------


//------------------------------------------------------------------
//------------------------------------------------------------------
int MetData::printMetData()
{

	// PRCP
	printf("\n\nPRCP\n");
	for(size_t t = 0; t < stps; t++) {
		printf("%lu ", t);
		for(size_t s =0; s < nr_prcp_stats; s++){
			printf("%.2f ", prcp[s][t] );
		}
		printf("\n");
	}

	/*
	printf("\n\nTMAX\n");
	
	// TMAX
	for(int t=0; t < stps; t++) {
		printf("%d ", t);
		for(int s =0; s < nr_tmax_stats; s++){
			printf("%.2f ", tmax[s][t] );
		}
		printf("\n");
	}
    */

	
	return 0;
}
//------------------------------------------------------------------


//------------------------------------------------------------------
int MetData::calcNrStps()
{
	double seconds;
	seconds = difftime(endxtime.getEpoch(),  startxtime.getEpoch() );
	stps = int(seconds) / dt;
	
	// Diff between start and stop date will give one step to little.
	// If we run the model for 1 and 2 jan. We need to allocate two steps, and not one.
	stps += 1;

	if(stps < 1 || stps > MAX_STPS) { 
		printf("ERROR something wrong with number of timesteps stps= %lu\n", stps);
		printf("stps > MAX_STPS(%d)\n", MAX_STPS);
		printf("Start date %d %d %d %d\n", 
			startxtime.getYear(), startxtime.getMonth(), startxtime.getDay(), startxtime.getHour()  );

		printf("End date %d %d %d %d\n", 
			endxtime.getYear(), endxtime.getMonth(), endxtime.getDay(), endxtime.getHour()  );

		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	gconfig->stps = stps;
	
	return stps;
}
//------------------------------------------------------------------
int MetData::readMetData()
{

    printf("Reading %s with %lu prcp stations \n", gconfig->prcpdatafile.c_str() , nr_prcp_stats);
    
	readOneMetFile(prcpstats, prcp, nr_prcp_stats, gconfig->prcpdatafile );

	// Loop over all prcp data and check if we have any negative values.
	for(size_t s = 0; s < nr_prcp_stats; s++) {
		for(size_t t = 0; t < stps; t++) {
			if(prcp[s][t] < 0.0 || isnan(prcp[s][t] ||   prcp[s][t] > MAX_DAILY_PRCP ) ) {
				printf("Error: Negative PRCP value found at station %s  time step %lu, prcp[s][t] = %.2f \n", 
					prcpstats[s]->name.c_str(), t, prcp[s][t] );
				printf("Exiting program\n");
				printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}
		}
	}

	printf("Reading %s with %lu airt stations \n", gconfig->airtdatafile.c_str() , nr_tavg_stats);
	readOneMetFile(tavgstats, tavg, nr_tavg_stats, gconfig->airtdatafile);

	// Check that airtemperature is within +- 60 degrees Celsius
	for(size_t s = 0; s < nr_tavg_stats; s++) {
		for(size_t t = 0; t < stps; t++) {
			if(tavg[s][t] < -60.0 || tavg[s][t] > 60.0 || isnan(tavg[s][t]) ) {
				printf("Error: Unrealistic TAVG value found at station %s  time step %lu, tavg[s][t] = %.2f \n", 
					tavgstats[s]->name.c_str(), t, tavg[s][t] );
				printf("Exiting program\n");
				printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}
		}
	}	

	ReadOneStationFile(prcpstats, gconfig->prcpstationfile);
	ReadOneStationFile(tavgstats, gconfig->airtstationfile);
	ReadPrcpStationNames(gconfig->prcpdatafile, gconfig->prcpstationfile);
	ReadAirtStationNames( gconfig->airtdatafile,  gconfig->airtstationfile);

    if(gconfig->mode_test_snow2l) {
		printf("Now we read in the extra climate data \n");
		readOneMetFile(shortradstats, shortrad, nr_shortrad_stats, gconfig->shortraddatafile);
		ReadOneStationFile(shortradstats, gconfig->shortradstationfile);
		readOneMetFile(rhstats, rh, nr_rh_stats, gconfig->relhumdatafile);
		ReadOneStationFile(rhstats, gconfig->relhumstationfile);
		readOneMetFile(windstats, wind, nr_wind_stats, gconfig->winddatafile);
		ReadOneStationFile(windstats, gconfig->windstationfile);
	}

	if(gconfig->use_radiation_data) {
		printf("starting to read Radiation data \n");
		readOneMetFile(shortradstats, shortrad, nr_shortrad_stats, gconfig->shortraddatafile);
		ReadOneStationFile(shortradstats, gconfig->shortradstationfile);
		cout << " Done reading file " << gconfig->shortraddatafile << endl;
		ReadShortradStationNames(gconfig->shortraddatafile, gconfig->shortradstationfile);
		for(size_t s = 0; s < nr_shortrad_stats; s++) {
			for(size_t t = 0; t < stps; t++) {
				if(!std::isfinite(shortrad[s][t]) || shortrad[s][t] < 0.0) {
					fprintf(stderr, "ERROR: Radiation must be finite and not negative. Station %s  time step %lu  value %.4f  file %s\n",
						shortradstats[s]->name.c_str(), t + 1, shortrad[s][t], gconfig->shortraddatafile.c_str());
					exit(EXIT_FAILURE);
				}
			}
		}
	}

	printf("Done reading metdata\n");
	return 0;
}
//------------------------------------------------------------------
void MetData::ReadOneStationFile( Station **stations  , string stationfile) {

    ifstream myfile;
    string line;
    Line line_obj;
	string str_token;

    size_t n = 0;
	size_t idnr;

	myfile.open(stationfile.c_str());

	if (!myfile.is_open()) 	{
		cout << "The file " << stationfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    getline(myfile, line);  // Scip header line 

    while(!myfile.eof()){
        getline(myfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) {  // Line is not empty and doesn't start with # (hash/pound sign)

			// IDNR	utm32_x	utm32_y	Elev
			// 46450	378010.37	6634526.71	393
			// 46460	377655.25	6633624.54	390

			str_token = line_obj.extractNextElementFromLine(&line);
			idnr = size_t ( atoi(str_token.c_str() ) );

			if(idnr != stations[n]->idnr) {
				cout << "The stationfile " << stationfile << " doesnt have the same IDNR as in the metdata\n";
				cout << "Expected IDNR: " << stations[n]->idnr << " but found: " << idnr << "\n";
				cout << "File: " << stationfile << "\n";
				cout << "Line number in file: " << n+2 << "\n"; // +2 because we skipped the header and n is 0-indexed

				printf("Exiting program\n");
				printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
				exit(EXIT_FAILURE);
			}

			str_token = line_obj.extractNextElementFromLine(&line);
			stations[n]->utmEast = atof(str_token.c_str() );

			str_token = line_obj.extractNextElementFromLine(&line);
			stations[n]->utmNorth = atof(str_token.c_str() );

			str_token = line_obj.extractNextElementFromLine(&line);
			stations[n]->elevation = atof(str_token.c_str() );

			n++;
        }
    }

	myfile.close();

}
//--------------------------------------------------------------------------------
// We read in names from datafile and stationfile and check that they are equal.
// We also save names for later use.
void MetData::ReadPrcpStationNames( string datafile, string stationfile) {
	ifstream mydatafile;
	ifstream mystationfile;

	size_t nr_cols;
	string line;
	string idnr;
	string str_date;
	string tmpdate;
	string value;
    Line line_obj;
	string str_token;

	vector<string> prcp_names_from_stationlist{};

	// Read station names from datafile
	mydatafile.open(datafile.c_str() );
	if (mydatafile.is_open()) 	{
		if(gconfig->verbose) {
			cout << "Opening the file " << datafile << " for reading. \n";
		}
	} else {
		cout << "The file " << datafile << " could not be found/opened. \n";
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    // The first line should not be empty and contain the index of all stations
    getline(mydatafile, line);
    nr_cols = line_obj.calcNrCols(&line);
    // Dummy containing the word "Date".
    idnr = line_obj.extractNextElementFromLine(&line);
    // Extracting the id/names for each coloumn.
    for(size_t c = 1; c < nr_cols; c++) {
        idnr = line_obj.extractNextElementFromLine(&line);
        line_obj.removeWhites(&idnr);
        this->prcp_station_names.push_back(idnr);
    }
	mydatafile.close();
	//---------------------------------------------

	mystationfile.open(stationfile.c_str());
	if (!mystationfile.is_open()) 	{
		cout << "The file " << stationfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}
    getline(mystationfile, line);  // Scip header line 
    while(!mystationfile.eof()){
        getline(mystationfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) {  // Line is not empty and doesn't start with # (hash/pound sign)
			// IDNR	utm32_x	utm32_y	Elev
			// 46450	378010.37	6634526.71	393
			str_token = line_obj.extractNextElementFromLine(&line);
			prcp_names_from_stationlist.push_back(str_token);
        }
    }
	mystationfile.close();

	if(prcp_names_from_stationlist.size() != this->prcp_station_names.size()   ) {
		cout << "ERROR: Something wrong with stations in datafile and stationfile" << endl; 
		cout << "Datafile    = " << datafile    << " has " << prcp_station_names.size()          << " stations " << endl;
		cout << "Stationfile = " << stationfile << " has " << prcp_names_from_stationlist.size() << " stations " << endl;
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	} 

	// Now we check that each name is also the same.
	for (size_t s = 0; s < prcp_names_from_stationlist.size(); s++) {
		
		if (prcp_names_from_stationlist[s] != prcp_station_names[s]) { 
			std::cout << "ERROR:  Strings are NOT equal" << std::endl;
			cout << prcp_names_from_stationlist[s] << " " << prcp_station_names[s]  << endl;
			cout << "ERROR: Something wrong with stations in datafile and stationfile" << endl; 
			cout << "Datafile    = " << datafile    << " has " << prcp_station_names.size()          << " stations " << endl;
			cout << "Stationfile = " << stationfile << " has " << prcp_names_from_stationlist.size() << " stations " << endl;
			printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
			exit(EXIT_FAILURE);
		}

		this->prcpstats[s]->name = prcp_station_names[s];
	}


}
//------------------------------------------------------------------
// The radiation stations are matched by position, so the station names (not only the numeric part
// checked in ReadOneStationFile) must come in the same order in the datafile and the stationfile.
void MetData::ReadShortradStationNames( string datafile, string stationfile) {

	Line line_obj;
	string line;

	ifstream mydatafile(datafile.c_str());
	if (!mydatafile.is_open()) {
		cout << "The file " << datafile << " could not be found/opened. \n";
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}
	getline(mydatafile, line);
	size_t nr_cols = line_obj.calcNrCols(&line);
	line_obj.extractNextElementFromLine(&line);  // The word "Date"
	this->shortrad_station_names.clear();
	for(size_t c = 1; c < nr_cols; c++) {
		string name = line_obj.extractNextElementFromLine(&line);
		line_obj.removeWhites(&name);
		this->shortrad_station_names.push_back(name);
	}
	mydatafile.close();

	ifstream mystationfile(stationfile.c_str());
	if (!mystationfile.is_open()) {
		cout << "The file " << stationfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}
	vector<string> names_from_stationlist;
	getline(mystationfile, line);  // Skip header line
	while(getline(mystationfile, line)) {
		if(line.length() > 0 && line[0] != '#') {
			string name = line_obj.extractNextElementFromLine(&line);
			line_obj.removeWhites(&name);
			names_from_stationlist.push_back(name);
		}
	}
	mystationfile.close();

	if(names_from_stationlist != this->shortrad_station_names || names_from_stationlist.size() != this->nr_shortrad_stats) {
		cout << "ERROR: The radiation stations in the datafile and the stationfile are not the same, or not in the same order" << endl;
		cout << "Datafile    = " << datafile    << " has " << shortrad_station_names.size()     << " stations " << endl;
		cout << "Stationfile = " << stationfile << " has " << names_from_stationlist.size() << " stations " << endl;
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	for(size_t s = 0; s < names_from_stationlist.size(); s++) {
		this->shortradstats[s]->name = shortrad_station_names[s];
	}
}
//------------------------------------------------------------------
void MetData::ReadAirtStationNames( string datafile, string stationfile) {

	ifstream mydatafile;
	ifstream mystationfile;

	size_t nr_cols;
	string line;
	string idnr;
	string str_date;
	string tmpdate;
	string value;
    Line line_obj;
	string str_token;

	vector<string> airt_names_from_stationlist{};

	// Read station names from datafile
	mydatafile.open(datafile.c_str() );
	if (mydatafile.is_open()) 	{
		if(gconfig->verbose) {
			cout << "Opening the file " << datafile << " for reading. \n";
		}
	} else {
		cout << "The file " << datafile << " could not be found/opened. \n";
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    // The first line should not be empty and contain the index of all stations
    getline(mydatafile, line);
    nr_cols = line_obj.calcNrCols(&line);
    // Dummy containing the word "Date".
    idnr = line_obj.extractNextElementFromLine(&line);
    // Extracting the id/names for each coloumn.
    for(size_t c = 1; c < nr_cols; c++) {
        idnr = line_obj.extractNextElementFromLine(&line);
        line_obj.removeWhites(&idnr);
        this->airt_station_names.push_back(idnr);
    }
	mydatafile.close();
	//---------------------------------------------

	mystationfile.open(stationfile.c_str());
	if (!mystationfile.is_open()) 	{
		cout << "The file " << stationfile << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}
    getline(mystationfile, line);  // Scip header line 
    while(!mystationfile.eof()){
        getline(mystationfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) {  // Line is not empty and doesn't start with # (hash/pound sign)
			// IDNR	utm32_x	utm32_y	Elev
			// 46450	378010.37	6634526.71	393
			str_token = line_obj.extractNextElementFromLine(&line);
			airt_names_from_stationlist.push_back(str_token);
        }
    }
	mystationfile.close();
	
	if(airt_names_from_stationlist.size() != this->airt_station_names.size()   ) {
		cout << "ERROR: Something wrong with stations in datafile and stationfile" << endl; 
		cout << "Datafile    = " << datafile    << " has " << airt_station_names.size()          << " stations " << endl;
		cout << "Stationfile = " << stationfile << " has " << airt_names_from_stationlist.size() << " stations " << endl;
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	} 

	// Now we check that each name is also the same.
	for (size_t s = 0; s < airt_names_from_stationlist.size(); s++) {
		
		if (airt_names_from_stationlist[s] != airt_station_names[s]) { 
			std::cout << "Strings are NOT equal" << std::endl;
			cout << airt_names_from_stationlist[s] << " " << airt_station_names[s]  << endl;
			cout << "ERROR: Something wrong with stations in datafile and stationfile" << endl; 
			cout << "Datafile    = " << datafile    << " has " << airt_station_names.size()          << " stations " << endl;
			cout << "Stationfile = " << stationfile << " has " << airt_names_from_stationlist.size() << " stations " << endl;
			printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
			exit(EXIT_FAILURE);
		}

		this->tavgstats[s]->name = airt_station_names[s];
	}

}
//------------------------------------------------------------------
// We define one standard reading method for the metdata files. 
// This will be used to read PRCP, TMAX and TMIN files. 
void MetData::readOneMetFile(Station **stations , double **data, size_t nr_stations, string inputfile) {
	ifstream mydatafile;
	size_t nr_cols;
	string line;
	string idnr;
	string str_date;
	string tmpdate;
	string value;
    Line line_obj;
    size_t t;  // Current timestep
    size_t s;  // Current station
    double v; // Value of data

	mydatafile.open(inputfile.c_str() );

	if (mydatafile.is_open()) 	{
        // Do nothing
		if(gconfig->verbose) {
			cout << "Opening the file " << inputfile << " for reading. \n";
		}

	} else {
		cout << "The file " << inputfile << " could not be found/opened. \n";
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    // The first line should not be empty and contain the index of all stations.
    getline(mydatafile, line);

    nr_cols = line_obj.calcNrCols(&line);

	if(  ( nr_cols-1)  != nr_stations ) {
		printf("Number of coloumns in inputfile does not match nr_stations\n");
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	//---- remove late 
    // Dummy col. containing the word "Date".
    idnr = line_obj.extractNextElementFromLine(&line);
    // Extracting the id numbers for each coloumn.
    for(size_t c = 1; c < nr_cols; c++) {
        idnr = line_obj.extractNextElementFromLine(&line);
        line_obj.removeWhites(&idnr);
        stations[c-1]->idnr = atoi(idnr.c_str()  );
		// Lagre navnene på alle stasjonene og sett dem på 
    }
	

	t = 0;

	Xtime  xtime;

    // Now we read the rest of the file
    while(!mydatafile.eof()){

        getline(mydatafile, line);

		string tmpline = line;




        if( line.length()  > 0 && ( line[0] != '#') ) {   // Line is not empty and doesn't start with # (hash/pound sign)
            str_date = line_obj.extractNextElementFromLine(&line);
            line_obj.removeWhites(&str_date);

            if( !xtime.setDate(str_date) ) {
		        printf("ERROR in str_date: %s in file: %s\n", str_date.c_str(), inputfile.c_str() );
                printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		        exit(EXIT_FAILURE);
            }

			if(t >= stps) {
				fprintf(stderr, "ERROR: Too many timesteps in climate file %s\n", inputfile.c_str());
				exit(EXIT_FAILURE);
			}
			if(gconfig && gconfig->existStartStateFile &&
			   static_cast<long long>(xtime.getEpoch()) !=
			       static_cast<long long>(gconfig->startxtime.getEpoch()) +
			       static_cast<long long>(t) * static_cast<long long>(gconfig->dt)) {
				fprintf(stderr, "ERROR: Climate timestamp %s at timestep %zu in %s does not match STARTDATE and DT\n",
					str_date.c_str(), t + 1, inputfile.c_str());
				exit(EXIT_FAILURE);
			}
			year[t]  = xtime.getYear();
			month[t] = xtime.getMonth();
			day[t]   = xtime.getDay();
			hour[t]  = xtime.getHour();

            for(size_t c=1; c<nr_cols; c++) {
				
                value = line_obj.extractNextElementFromLine(&line);
                line_obj.removeWhites(&value);
                s = c-1;
				
                // Here we search for everything that is not in "0123456789-."
                size_t found=value.find_first_not_of(NUMERIC);

                if (found!=string::npos) {
                    cout << "ERROR: There are characters in the data that are not digits\n";
                    cout << "String=" << value << " character " << value[found];
                    cout << " at position " << int(found) << endl;
                    printf("BAD data in datafile: %s \n",inputfile.c_str() );
					printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
                    exit(EXIT_FAILURE);
                }


				size_t nr_cols_in_line = line_obj.calcNrCols(&tmpline);
				// printf("Number of columns in line: %zu\n", nr_cols_in_line);
				if(  ( nr_cols_in_line-1)  != nr_stations ) {
					printf("Number of coloumns in inputfile does not match nr_stations\n");
					printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
					exit(EXIT_FAILURE);
				}

                if(sscanf(value.c_str(),  "%lf",&v) == EOF) {
                    printf("BAD data in datafile: %s \n",inputfile.c_str() );
					printf("Value read: %s\n", value.c_str());
					printf("Timestep t=%lu  Station s=%lu\n", t, s);
					printf("columns read = %zu\n", c-1);
					printf("Line content: %s\n", tmpline.c_str());
					printf("Expected format: numeric value\n");
                    printf("In timestep t=%lu  station s=%lu\n", t, s);
					printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
                    exit(EXIT_FAILURE);
                }
				
				if(s > (nr_stations-1)) {
					printf("Mismatch between allocated space and nr stats\n");
					printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
					exit(EXIT_FAILURE);
				}
				
				data[s][t] = (float)(v);
            }
		t += 1;
		}
	}


	
	if(t != stps) {
		printf("Number of timesteps in inputfile does not match datediff\n");
		cout << " Expected timesteps: " << stps << "  Found timesteps: " << t << endl;
		cout << " Input file: " << inputfile << endl;
		printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}
	mydatafile.close();

}
//------------------------------------------------------------------
//------------------------------------------------------------------



