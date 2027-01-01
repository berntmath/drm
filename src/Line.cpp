/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Line.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Parses delimited input lines into model data elements.

********************************************************************************/

#include "Drm.h"

Line::Line() { };
Line::~Line() { };

////////////////////////////////////////////////////////////////////
string Line::extractNextElementFromLine(string* line)
{
	int tmp = line->find_first_not_of(DELIMITER); 		// Erase whitespace in front,
	line->erase(0, tmp);								// if any.
	tmp = line->find_first_of(DELIMITER);
	string result =  line->substr(0,tmp);				// Extract element
	(void) line->find_first_not_of(DELIMITER, tmp);
	line->erase(0, tmp);								// Erase element and whitespace
	return result;
}
////////////////////////////////////////////////////////////////////


////////////////////////////////////////////////////////////////////
// Calculates number of coloumns in line
size_t Line::calcNrCols(string* line)
{
	size_t cols;
	int end_of_line;

	string tmp_str;
	string word;

	tmp_str = *line;
	end_of_line =  0;
    cols=0;

	while (end_of_line ==0) {
        word = extractNextElementFromLine(&tmp_str);
        if( word.length() > 0 ) cols++;

        if( tmp_str.length() < 1 ) return cols;


        if(cols > MAX_WORDS ) {
            cout << "ERROR:  Too many coloumns in line: " << *line << "\n";
            cout << "Maximum allowed coloumns is set to " << MAX_WORDS << "\n";
            printf("In file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            printf("Exiting program\n");
            exit(EXIT_FAILURE);
        }


    }
    return cols;
}
////////////////////////////////////////////////////////////////////



////////////////////////////////////////////////////////////////////
// Method extracts the last word(token) from the line
// it also removes it from the input line

string Line::extractLastElementFromLine(string* line)
{
    int tmp;
    string result;

	tmp = line->find_first_not_of(DELIMITER); 		// Erase whitespace in front, if any
	line->erase(0, tmp);

	tmp = line->find_last_not_of(DELIMITER); 		// Erase whitespace at the end, if any
	line->erase(tmp+1, line->length() );

	tmp = line->find_last_of(DELIMITER);
	
	// If we dont find any delimiter
    // it means we are at the very last word, or have an empty string. 
    if(int(tmp) < 0) { 
        // We have not found any delimeter.
        // We return the string itself.
        result = line->substr(0,line->length());
        line->erase(0, line->length());
        return result;
    }

    result =  line->substr(tmp,line->length());     // Extract last element

	line->erase(tmp, line->length());			    // Erase element and whitespace

  	tmp = result.find_first_not_of(DELIMITER); 		// Erase whitespace in front, if any

	result.erase(0, tmp);

	return result;
}
////////////////////////////////////////////////////////////////////


////////////////////////////////////////////////////////////////////
// Method remove white space at beginning and end of string

int Line::removeWhites(string* line)
{
    int tmp;

	tmp = line->find_first_not_of(DELIMITER); 		// Erase whitespace in front, if any
	line->erase(0, tmp);

	tmp = line->find_last_not_of(DELIMITER); 		// Erase whitespace at the end, if any
    line->erase(tmp+1, line->length() );

	return 0;
}
////////////////////////////////////////////////////////////////////



////////////////////////////////////////////////////////////////////
// Method finds the longitude in the line
double Line::findLongitude(string* line) {

    int found_long;
    int found_digit;
    int comma_pos;

    string tmp_str;
    string last_col;
    string str_lon;
    string str_lat;
    string str_elev;

    double lat;
    double lon;
    double elev;

    tmp_str = *line;
    found_long = 0;
    found_digit = 0;

    lon = -1.0;

    // First we are looking for the coloumn that has a digit in it.
    // This should be longitude
    // We search from the end and forward

    while ( found_long == 0) {
    	last_col = extractLastElementFromLine(&tmp_str);
        // Loop over string and search for digits.
        if ( checkDigit(last_col) ==1) {
                found_digit = 1;
                found_long = 1;
        }
    }


    if(found_digit ==0) return -9999.9;

    // We now assume that we are at longitude.
    str_lon  = last_col;
    str_lat  = extractLastElementFromLine(&tmp_str);
    str_elev = extractLastElementFromLine(&tmp_str);

    if ( checkDigit(str_lon)  !=1) { return -9999.9;}
    if ( checkDigit(str_lat)  !=1) { return -9999.9;}
    if ( checkDigit(str_elev) !=1) { return -9999.9;}

    comma_pos = int(str_lon.find(','));
    if(comma_pos > -1) str_lon[comma_pos] = '.';

    comma_pos = int(str_lat.find(','));
    if(comma_pos > -1) str_lat[comma_pos] = '.';

    comma_pos = int(str_elev.find(','));
    if(comma_pos > -1) str_elev[comma_pos] = '.';

    if(sscanf(str_lon.c_str(),  "%lf",&lon) == EOF) return -9999.9;
    if(sscanf(str_lat.c_str(),  "%lf",&lat) == EOF) return -9999.9;
    if(sscanf(str_elev.c_str(), "%lf",&elev) == EOF) return -9999.9;

    if(elev < 0 || elev > 3000) return -9999.9;
    if ( lat < -90 || lat > 90 ) return -9999.9;
    if ( lon < -180 || lon > 180 ) return -9999.9;

    return lon;
}
////////////////////////////////////////////////////////////////////




////////////////////////////////////////////////////////////////////
// Method finds the latitude in the line
double Line::findLatitude(string* line) {
    int found_long;
    int found_digit;

    int comma_pos;

    string tmp_str;
    string last_col;

    string str_lon;
    string str_lat;
    string str_elev;

    double lat;
    double lon;
    double elev;

    tmp_str = *line;

    found_long = 0;
    found_digit = 0;

    lat = -9999.9;

    // First we are looking for the coloumn that has a digit in it.
    // This should be longitude
    // We search from the end and forward

    while ( found_long == 0) {
    	last_col = extractLastElementFromLine(&tmp_str);
        // Loop over string and search for digits.
        if ( checkDigit(last_col) ==1) {
                found_digit = 1;
                found_long = 1;
        }
    }

    if(found_digit ==0) return -9999.9;


    // We now assume that we are at longitude.
    str_lon  = last_col;
    str_lat  = extractLastElementFromLine(&tmp_str);
    str_elev = extractLastElementFromLine(&tmp_str);

    if ( checkDigit(str_lon)  !=1) { return -9999.9;}
    if ( checkDigit(str_lat)  !=1) { return -9999.9;}
    if ( checkDigit(str_elev) !=1) { return -9999.9;}

    comma_pos = int(str_lon.find(','));
    if(comma_pos > -1) str_lon[comma_pos] = '.';

    comma_pos = int(str_lat.find(','));
    if(comma_pos > -1) str_lat[comma_pos] = '.';

    comma_pos = int(str_elev.find(','));
    if(comma_pos > -1) str_elev[comma_pos] = '.';

    if(sscanf(str_lon.c_str(),  "%lf",&lon) == EOF) return -9999.9;
    if(sscanf(str_lat.c_str(),  "%lf",&lat) == EOF) return -9999.9;
    if(sscanf(str_elev.c_str(), "%lf",&elev) == EOF) return -9999.9;

    if(elev < 0 || elev > 3000) return -9999.9;
    if ( lat < -90 || lat > 90 ) return -9999.9;
    if ( lon < -180 || lon > 180 ) return -9999.9;


    return lat;
}
////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////
// Method finds the elevation in the line
double Line::findElevation(string* line) {

    int found_long;
    int found_digit;

    int comma_pos;

    string tmp_str;
    string last_col;
    string str_lon;
    string str_lat;
    string str_elev;

    double lat;
    double lon;
    double elev;

    tmp_str = *line;

    found_long = 0;
    found_digit = 0;

    elev = -1.0;

    // First we are looking for the coloumn that has a digit in it.
    // This should be longitude
    // We search from the end and forward

    while ( found_long == 0) {
    	last_col = extractLastElementFromLine(&tmp_str);
        // Loop over string and search for digits.
        if ( checkDigit(last_col) ==1) {
                found_digit = 1;
                found_long = 1;
        }
    }

    if(found_digit ==0) return -1.0;


    // We now assume that we are at longitude.
    str_lon  = last_col;
    str_lat  = extractLastElementFromLine(&tmp_str);
    str_elev = extractLastElementFromLine(&tmp_str);

    if ( checkDigit(str_lon)  !=1) { return -1.0;}
    if ( checkDigit(str_lat)  !=1) { return -1.0;}
    if ( checkDigit(str_elev) !=1) { return -1.0;}

    comma_pos = int(str_lon.find(','));
    if(comma_pos > -1) str_lon[comma_pos] = '.';

    comma_pos = int(str_lat.find(','));
    if(comma_pos > -1) str_lat[comma_pos] = '.';

    comma_pos = int(str_elev.find(','));
    if(comma_pos > -1) str_elev[comma_pos] = '.';

    if(sscanf(str_lon.c_str(),  "%lf",&lon) == EOF) return -1.0;
    if(sscanf(str_lat.c_str(),  "%lf",&lat) == EOF) return -1.0;
    if(sscanf(str_elev.c_str(), "%lf",&elev) == EOF) return -1.0;

    if(elev < 0 || elev > 3000) return -1.0;

    return elev;
}
////////////////////////////////////////////////////////////////////


////////////////////////////////////////////////////////////////////
// Method finds the temperature in the input string.
double Line::findTemp(string line) {

    double tmin;
    int comma_pos;

    tmin = -99;

    if ( checkDigit(line) ==0)  return -99;

    comma_pos = int(line.find(','));
    if(comma_pos > -1) line[comma_pos] = '.';

    if(sscanf(line.c_str(),  "%lf",&tmin) == EOF) return -99;

    if(tmin < -50 || tmin > 50) return -99;

    return tmin;
}
////////////////////////////////////////////////////////////////////

////////////////////////////////////////////////////////////////////
// Method finds the temperature in the input string. 
double Line::findPrcp(string line) {

    double prcp;
    int comma_pos;

    prcp = -99;

    if ( checkDigit(line) ==0)  {
        if(  int(line.find('.')) == 0)  { return 0.0;}
        else { return -99; }
    }

    comma_pos = int(line.find(','));
    if(comma_pos > -1) line[comma_pos] = '.';

    if(sscanf(line.c_str(),  "%lf",&prcp) == EOF) return -99;

    if(prcp < 0 || prcp > 300) return -99;

    return prcp;
}
////////////////////////////////////////////////////////////////////







////////////////////////////////////////////////////////////////////
// Checks if string contains a digit.
int Line::checkDigit(string line){
    int myint;
    for(int c=0; c< int(line.length()); c++) {
        myint = isdigit(line[c]);
        if(myint != 0 ) return 1;
    }
return 0;
}
////////////////////////////////////////////////////////////////////



