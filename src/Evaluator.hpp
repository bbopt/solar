/*-------------------------------------------------------------------------------*/
/*  SOLAR - The solar thermal power plant simulator                              */
/*  https://github.com/bbopt/solar                                               */
/*                                                                               */
/*  Miguel Diago, Sebastien Le Digabel, Mathieu Lemyre-Garneau, Bastien Talgorn  */
/*                                                                               */
/*  Polytechnique Montreal / GERAD                                               */
/*  sebastien.le-digabel@polymtl.ca                                              */
/*                                                                               */
/*  This program is free software: you can redistribute it and/or modify it      */
/*  under the terms of the GNU Lesser General Public License as published by     */
/*  the Free Software Foundation, either version 3 of the License, or (at your   */
/*  option) any later version.                                                   */
/*                                                                               */
/*  This program is distributed in the hope that it will be useful, but WITHOUT  */
/*  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or        */
/*  FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License  */
/*  for more details.                                                            */
/*                                                                               */
/*  You should have received a copy of the GNU Lesser General Public License     */
/*  along with this program. If not, see <http://www.gnu.org/licenses/>.         */
/*                                                                               */
/*-------------------------------------------------------------------------------*/
#ifndef __EVALUATOR__
#define __EVALUATOR__

#include "helpFunctions.hpp"
#include "Global.hpp"
#include "Clock.hpp"
#include "Problem.hpp"
#include <iostream>
#include <ostream>
#include <fstream>
#include <algorithm>
#include <vector>
#include <string>
#include <cstring>
#include <stdint.h>
#include "RNG.hpp"

#ifdef USE_MPI
#include <mpi.h>
#endif

// result of one replication:
struct Replication_Result {
  int                 seed;
  bool                status;
  bool                simc;
  bool                cnt;
  std::string         err_msg;
  std::vector<double> outputs;
  std::vector<double> inter;    // intermediate outputs (may be empty)
  uint64_t            nb_draws; // number of RNG draws done by the simulation
};

// statistics accumulated over the replications:
struct Replication_Stats {

  static const int max_cnt_stop = 5;
  
  std::vector< std::vector<double> > output_matrix;
  std::vector<double>                means;
  std::vector<double>                vars;
  std::vector<double>                delta_abs;
  std::vector<int>                   M;
  int                                cnt_stop;

  explicit Replication_Stats ( int nbo ) :
    output_matrix ( nbo      ) ,
    means         ( nbo, 0.0 ) ,
    vars          ( nbo, 0.0 ) ,
    delta_abs     ( nbo, 0.0 ) ,
    M             ( nbo, 0   ) ,
    cnt_stop      ( 0        )   {}
};

class Evaluator {
        
private:

  static const int NB_INTERMEDIATE_OUTPUTS = 7;
  
  // status of a replication:
  enum { REP_CONTINUE , REP_STOP , REP_FAIL };

  const Problem         & _problem;
  std::vector<double *>   _x;
  double                * _outputs;
  double                * _intermediate_outputs;
  std::ostream          & _out;
  bool                    _use_mpi; // replications distributed with MPI (if compiled with USE_MPI)
  
  void display_x     ( int x_index ) const;
  void delete_x      ( void );
  void reset_outputs ( double v );

  bool compute_mean_var ( std::vector<double> & output       ,
			  int                   output_index ,
			  int                 & M            ,
			  double              & mean         ,
			  double              & var            ) const;

  // one evaluation:
  bool eval_x ( int           x_index              ,
		int           seed                 ,
		double        fidelity             ,
		bool        & simulation_completed ,
		bool        & cnt_eval             ,
		std::string & err_msg              ,
		bool          verbose                );

  // replications:
  static int  next_seed         ( int seed );
  static int  next_seed         ( int seed, uint64_t nb_draws, RNG_Stream & stream, int & nb_seed_draws );
  static void restore_RNG_state ( int seed, uint64_t nb_draws );
  
  void run_replication ( int                  x_index  ,
			 int                  seed     ,
			 double               fidelity ,
			 Replication_Result & res        );

  int process_replication ( int                        r                    ,
			    double                     replications         ,
			    const Replication_Result & res                  ,
			    Replication_Stats        & st                   ,
			    bool                     & simulation_completed ,
			    bool                     & cnt_eval             ,
			    std::string              & err_msg              ,
			    bool                       verbose                );

#ifdef USE_MPI
  static int mpi_size ( void );
  
  int replications_parallel ( int                 x_index              ,
			      int                 seed                 ,
			      double              fidelity             ,
			      double              replications         ,
			      int                 i_rep                ,
			      Replication_Stats & st                   ,
			      int               & rep_cnt              ,
			      bool              & simulation_completed ,
			      bool              & cnt_eval             ,
			      std::string       & err_msg              ,
			      bool                verbose                );
#endif
  
public:
        
  Evaluator ( const Problem & pb, std::ostream & out ) :
    _problem              ( pb                              ) ,
    _outputs              ( new double[pb.get_nb_outputs()] ) ,
    _intermediate_outputs ( NULL                            ) ,
    _out                  ( out                             ) ,
    _use_mpi              ( false                           )   { reset_outputs(1e20); }

  ~Evaluator ( void );

  int get_nb_input_points ( void ) const { return static_cast<int>(_x.size()); }
  
  bool read_x ( const std::string & x_file_name );

  bool set_x ( const double * x );
  
  void display_x ( void ) const;

  bool has_intermediate_outputs ( void ) const { return _intermediate_outputs; }

  // distribute the replications over the MPI processes
  // (all processes must then call eval_x() with the same arguments;
  // has no effect if the code is not compiled with USE_MPI):
  void set_use_mpi ( bool b ) { _use_mpi = b; }
  
  // multiple evaluations:
  bool eval_x ( int           x_index              ,
		int           seed                 ,
		double        fidelity             ,
		double        replications         ,
		bool        & simulation_completed ,
		bool        & cnt_eval             ,
		std::string & err_msg              ,
		bool          verbose                );

  void display_outputs              ( void ) const;
  void display_intermediate_outputs ( void ) const;
};

#endif
