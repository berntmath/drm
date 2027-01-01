/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Matrix.h
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Defines matrix operations and storage utilities used by the model.

********************************************************************************/


#ifndef MATRIX_H_
#define MATRIX_H_

#include <string>
#include <iostream>
#include <fstream>
#include <limits>


namespace BNN
{

#define MATRIX_NOT_INIT -999999.99
///////////////////////////////////////////////////////////////////////////////////////////
class Matrix {

public:

    double **data;
    int rows;
    int cols;
    double *min_scale;  // Array of colum wise minimum 
    double *max_scale;  // Array of colomwise maximum
    double *distances;  // Used in inverse distance method. 
    bool memory_allocated;

    Matrix(){
        memory_allocated = false;
    };

    //---------------------------------------------------------
    Matrix(int rows, int cols) {
        this->rows = rows;
        this->cols = cols;
        memory_allocated = true;
        try {
            data = new double*[rows];
            min_scale = new double[cols];
            max_scale = new double[cols];
            distances = new double[rows];
            for(int i = 0; i < rows; ++i) {
                data[i] = new double[cols];
            }
        }   
        catch(std::bad_alloc& exc) { printf("Error Mem alloc failed\n"); exit(0); }
        for(int r = 0; r<rows; r++) {
            for(int c = 0; c < cols; c++) {
                data[r][c]  = MATRIX_NOT_INIT; // To void crash, but make sure you mess the calculations. 
            }
        }
    };

    //------------------------------------------------------
    ~Matrix() {
        if(memory_allocated) {
            for(int r = 0; r < rows; ++r) {
                delete [] data[r];
            }
            delete [] data;
            delete [] min_scale;
            delete [] max_scale;
            delete [] distances;
        }
    };
    //-----------------------------------------------------


    //-----------------------------------------------------
    int minMaxScaling() {

        // Find min and max for each coloum
        for(int c = 0; c < cols; c++) {
            min_scale[c] = std::numeric_limits<double>::max();
            max_scale[c] = std::numeric_limits<double>::min();
            for(int r = 0; r<rows; r++) {
                if(data[r][c]  > max_scale[c] ) { 
                    max_scale[c] = data[r][c];
                }
                if(data[r][c]  < min_scale[c] ) { 
                    min_scale[c] = data[r][c];
                }
            }
        }

        // Scale the data
        for(int c = 0; c < cols; c++) {
            for(int r = 0; r<rows; r++) {
                data[r][c]  = (data[r][c] - min_scale[c]) / (max_scale[c] - min_scale[c]);
            }
        }

    return 0;
    }
    //-----------------------------------------------------


    //-----------------------------------------------------
    // Inverse Distance weighting. 
    // We use this to interpolate between reservoir values and generate more data (augmentation)
    double InverseDistanceWeighting(double x1 , double x2) {

        // https://en.wikipedia.org/wiki/Inverse_distance_weighting
        // Following Shepards method. 
        
        double pow_param = 4.0;
        double weight;
        double sum_weights = 0.0;
        double sum_weights_values = 0.0;

        // Calculate distance to all observations
        for(int r = 0; r<rows; r++) {
            distances[r] = ((x1 - data[r][0] )*(x1 - data[r][0] )) + ((x2 - data[r][1] )*(x2 - data[r][1] ));
            distances[r] = sqrt(distances[r]);

            if( distances[r] < 0.00001 ) {  // We are so close to a point that we return the value of the point. 
                return data[r][2];  
            }
            weight = 1.0 / pow (distances[r], pow_param);
            sum_weights += weight;
            sum_weights_values += (weight * data[r][2]);
        }

        return sum_weights_values/sum_weights;
    }
    //-----------------------------------------------------

    ////////////////////////////////////////////////////////////////////
    // Calculates number of coloumns in line
    int calcNrCols(std::string* line)
    {
	    int ncols;
	    int end_of_line;
	    std::string tmp_str;
	    std::string word;
	    tmp_str = *line;
	    end_of_line =  0;
	    ncols=0;
	    while (end_of_line ==0) {
            word = extractNextElementFromLine(&tmp_str);
            if( word.length() > 0 ) ncols++;
            if( tmp_str.length() < 1 ) return ncols;
            if(ncols > 1000 ) {
                printf("More than 1000 cols, is not allowed\n"); 
                exit(0);
            }
        }
        return ncols;
    }
    ////////////////////////////////////////////////////////////////////


    //---------------------------------------------------------
    int checkColsRows(std::string filename = "VOID999.TXT", size_t skiprows = 0) {
	    std::ifstream myfile;
	    std::string line;
        std::string word;
        std::cout << "Opening file " << filename << "\n";
        std::cout << "skiprows = " << skiprows << "\n";
	    myfile.open( filename.c_str() );
	    if (myfile.is_open()) 	{
            // Do nothing
    	} else {
	    	std::cout << "The file " << filename << " could not be found/opened. \n";
		    exit(0);
            return -1;
	    }
        for(size_t r = 0; r < skiprows; r++) { 
            getline(myfile, line);
        }
        this->rows = 0;
        while(!myfile.eof()){
            getline(myfile, line);
            // std::cout << line << "\n";
            if( line.length()  > 0 && ( line[0] != '#') ) {
                this->cols = calcNrCols(&line);
                this->rows++;
            }
        }
        myfile.close();

        printf("We found rows=%d  cols=%d\n", rows, cols );
        return 0;
    };
    /////////////////////////////////////////////////////////////////////////////////////////

    //---------------------------------------------------------
    std::string extractNextElementFromLine(std::string* line) {
        const std::string DELIMITER = " \n\t";  // Space, new line , tab
	    int tmp = line->find_first_not_of(DELIMITER); 		// Erase whitespace in front,
	    line->erase(0, tmp);					// if any.
	    tmp = line->find_first_of(DELIMITER);
	    std::string result =  line->substr(0,tmp);			// Extract element
	    tmp = line->find_first_not_of(DELIMITER, tmp);
	    line->erase(0, tmp);					// Erase element and whitespace
	return result;
    };


    //---------------------------------------------------------
    int loadtxt(std::string filename, size_t skiprows = 0) {
	    std::ifstream myfile_stream;
	    std::string line;
        std::string str_value;
        // std::cout << "Opening file " << filename << "\n";
	    myfile_stream.open(filename);

		if (!myfile_stream) {
			std::cout << "Error Opening File\n";
        }
		else {
            for(size_t s = 0; s < skiprows; s++) { 
                getline(myfile_stream, line);
            }

            for (int r = 0; r < rows; r++)
			{
                getline (myfile_stream,line);
                // Line is not empty and doesn't start with # (hash/pound sign)
                if( line.length()  > 0 && ( line[0] != '#') ) {
                    for(int c = 0; c < cols; c++) {
                        str_value = extractNextElementFromLine(&line);
                        data[r][c] = atof(str_value.c_str() );
                    }
                }
			}
        }
        return 0;   
    };
    //---------------------------------------------------------

    //---------------------------------------------------------
    int writetxt(std::string filename) {
        FILE *fp;
        fp = fopen (filename.c_str() ,"w");
        for(int r = 0; r < rows; r++) {
            for(int c = 0; c < cols; c++) {
                fprintf(fp, "%.4f ", data[r][c]);
            }
            fprintf(fp, "\n");
        }
        fclose (fp);
        return 0;   
    };
    //---------------------------------------------------------


    //---------------------------------------------------------
    void Print2Screen() {
        printf("-----------------------------------------\n");
        for(int r = 0; r < rows; r++) {
            for(int c = 0; c < cols; c++) {
                printf("%8.4f ", data[r][c]);
            }
            printf("\n");
        }
        printf("-----------------------------------------\n");
    };
    //---------------------------------------------------------

    //---------------------------------------------------------
    void SortByColumn(int sort_col) {
        if( sort_col > (this->cols - 1) ) {
            printf("Error: number of cols is less than sort col \n"); 
		    printf("file: %s  linenr: %d  function: %s \n", __FILE__ , __LINE__, __FUNCTION__ );
            exit(EXIT_FAILURE);
        }
        for(int i = 0; i < this->rows; ++i) {
            for(int j = 0; j < i; ++j) {
                if(data[j][sort_col] < data[i][sort_col]) {
                    std::swap(data[i], data[j]);
                }
            }
        }
    };
    //---------------------------------------------------------

};
///////////////////////////////////////////////////////////////////////////////////////////


} // namespace BNN


#endif /* MATRIX_H*/
