/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     TimeSeries.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Reads, stores, and processes time-series data used by model simulations.

********************************************************************************/
 
#include "Drm.h"
#include <bits/stdc++.h>

TimeSeries::TimeSeries() {
    this->mem_flag = false;
};

TimeSeries::TimeSeries(string datafilename, size_t dt) {
	ifstream myfile;
	string line;
    Line line_obj;
	string str_token;
	string str_date;
	size_t t = 0;
	struct tm my_tm;
	char buf[15];
	string str_key;
	std::map<string, double>::iterator itr;

    my_tm.tm_hour  = 0;
  	my_tm.tm_min   = 0;

	// First we check how many timesteps that are used.
	myfile.open(datafilename.c_str() );
	if (!myfile.is_open()) 	{
		cout << "The file " << datafilename << " could not be found/opened. \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

    getline(myfile, line);  // Scip header 
    while(!myfile.eof()){
        getline(myfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) { // Line is not empty and doesn't start with # (hash/pound sign)
			t++;
		}
	}
	myfile.close();

    // Allocate memory 
	this->stps    = t; 
	this->dt      = dt;

    try {
	    year            = new size_t[stps];
	    month           = new size_t[stps];
	    day             = new size_t[stps];
		hour            = new size_t[stps];
        data            = new double[stps];
    }
    catch(std::bad_alloc& exc) {
        printf("Error: Memory allocation failed. \n"); 
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
        exit(EXIT_FAILURE);
    }

    for(size_t t = 0; t < stps; t++) {
        year[t]         = NUM_NOT_INITIALIZED;
        month[t]        = NUM_NOT_INITIALIZED;
        day[t]          = NUM_NOT_INITIALIZED;
		hour[t]         = NUM_NOT_INITIALIZED;
    	data[t]         = -1.0*NUM_NOT_INITIALIZED;
    }

    // Now read in the data series 
	myfile.open(datafilename.c_str() );

	if (!myfile.is_open()) 	{
		cout << "The file " << datafilename << " could not be found/opened \n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	} 

    getline(myfile, line);    	// Scip header row
    t = 0;

	Xtime xtime;

    while(!myfile.eof()){
        getline(myfile, line);
        if( line.length()  > 0 && ( line[0] != '#') ) { // Line is not empty and doesn't start with # (hash/pound sign)

			str_date  = line_obj.extractNextElementFromLine(&line);

            if( !xtime.setDate(str_date) ) {
		        printf("ERROR in str_date: %s in file: %s\n", str_date.c_str(), datafilename.c_str() );
                printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		        exit(EXIT_FAILURE);
            }

			year[t]  = xtime.getYear();
			month[t] = xtime.getMonth();
			day[t]   = xtime.getDay();
			hour[t]  = xtime.getHour();

			str_token = line_obj.extractNextElementFromLine(&line);
            data[t] = atof(str_token.c_str() );

			if(data[t]  >= -0.000000001) {
    			vector_ts.push_back(data[t]);
			}

  			my_tm.tm_year  = int(year[t]) - 1900;
  			my_tm.tm_mon   = int(month[t]) - 1;
  			my_tm.tm_mday  = int(day[t]);
			my_tm.tm_hour  = int(hour[t]);

			strftime(buf, 15, "%Y%m%d%H", &my_tm);

			str_key = string(buf);

			if( map_data.count(string(buf)) > 0) { 
      			itr = map_data.find(str_key);
      			itr->second = data[t];
			} else {
				map_data.insert(make_pair(str_key, data[t] ));
			}
			t++;
		}
	}

	sort(vector_ts.begin(), vector_ts.end());
	size_t median_idx = size_t(vector_ts.size() / 2);

	// A quick and dirty size check, we need more than 40 timesteps in the data
	if(median_idx < 20) {
		cout << "We found too few datapoints in the timeseriesfile " << datafilename << "\n";
		printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
		exit(EXIT_FAILURE);
	}

	this->Q50 = vector_ts[median_idx];
	
	median_idx = size_t(double(vector_ts.size())*0.8);

	this->Q20 = vector_ts[median_idx];  // 20 % highest streamflow levels. 


	myfile.close();
    this->mem_flag = true;
};
//----------------------------------------------------

//----------------------------------------------------
TimeSeries::~TimeSeries() {
	if(mem_flag) {
		delete [] data;
        delete [] year;
        delete [] month;
        delete [] day;
		delete [] hour;
	}
};
//----------------------------------------------------

