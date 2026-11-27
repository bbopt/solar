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
#include "Evaluator.hpp"

/*-----------------------------------------*/
/*                destructor               */
/*-----------------------------------------*/
Evaluator::~Evaluator ( void ) {
  delete_x();
  delete [] _outputs;
  if ( _intermediate_outputs )
    delete [] _intermediate_outputs;
}

/*-----------------------------------------*/
/*          display one input point        */
/*-----------------------------------------*/
void Evaluator::display_x ( int x_index ) const {
  for ( int i = 0 ; i < _problem.get_n() ; ++i )
    _out << _x[x_index][i] << " ";
}

/*-----------------------------------------*/
/*             display all inputs          */
/*-----------------------------------------*/ 
void Evaluator::display_x ( void ) const {
  _out << std::setprecision(12);
  for ( size_t k = 0 ; k < _x.size() ; ++k ) {
    _out << "input point #" << k+1 << ": ( ";
    display_x(static_cast<int>(k));
    _out << ")" << std::endl;
  }
}

/*-----------------------------------------*/
/*              clear inputs               */
/*-----------------------------------------*/
void Evaluator::delete_x ( void ) {
  for ( size_t i = 0 ; i < _x.size() ; ++i )
    delete [] _x[i];
  _x.clear();
}

/*-----------------------------------------*/
/*               read inputs               */
/*-----------------------------------------*/
bool Evaluator::read_x ( const std::string & x_file_name ) {

  delete_x();
  
  std::ifstream in ( x_file_name.c_str() );
  if ( in.fail() ) {
    in.close();
    return false;
  }

  int n = _problem.get_n();
    
  while ( !in.eof() ) {

    double * x = new double[n];

    for ( int i = 0 ; i < n ; ++i ) {
      in >> x[i];
      if ( in.fail() ) {
	in.close();
	delete [] x;
	delete_x();
	return false;
      }
      in >> std::ws;
    }

    _x.push_back(x);
  }
  in.close();
  return true;
}

/*-----------------------------------------*/
/*          define one input point         */
/*-----------------------------------------*/
bool Evaluator::set_x ( const double * x ) {
  delete_x();
  int n = _problem.get_n();
  double * xx = new double[n];
  for ( int i = 0 ; i < n ; ++i )
    xx[i] = x[i];
  _x.push_back(xx);
  return true;
}

/*------------------------------------------------------------*/
/*   Compute the mean and the coefficient of variation        */
/*   for one vector values of the same output                 */
/*   The best 80% of the values are considered                */
/*------------------------------------------------------------*/
bool Evaluator::compute_mean_var ( std::vector<double> & output       ,
				   int                   output_index ,
				   int                 & M            ,
				   double              & mean         ,
				   double              & var            ) const {

  mean = var = 0.0;
  M = 0;
 
  if ( output.empty() ) {
    mean = var = 1e20;
    return false;
  }
    
  if ( output.size() == 1 ) {
    mean = output[0];
    var  = 0.0;
    return true;
  }

  size_t i;  
  size_t n = output.size();

  mean = 0.0;

  int nb_fails = 0;
  
  for ( i = 0 ; i < n ; ++i ) {
    if ( output[i] == 1e20 ) {
      ++nb_fails;
    }
    else
      mean += output[i];
  }
  
  // number of valid samples:
  M = static_cast<int>(n)-nb_fails;
  
  // security checks on the number of valid samples
  // (we do not accept more than 20% of failures):
  if ( M < 2 || nb_fails > n*0.2 ) {
    mean = var = 1e20;
    return false;
  }
  
  mean = mean / M;
    
  var = 0.0;

  if ( _problem.is_stochastic(output_index) ) {
    for ( i = 0 ; i < n ; ++i ) {
      if ( output[i] != 1e20 )
	var += pow(output[i]-mean,2.0);
    }
    // sample variance:
    var = var / ( M - 1.0 );
  }
  
  return true;
}

/*------------------------------------------------------------*/
/*       seed update between two consecutive replications     */
/*------------------------------------------------------------*/
/*  The seed of replication r+1 depends on the RNG state      */
/*  after replication r: after RNG::set_seed(seed), the       */
/*  simulation consumes nb_draws numbers, then one (or two)   */
/*  more draws give the next seed. These draws are the        */
/*  (seed+nb_draws+1)-th (and (seed+nb_draws+2)-th) numbers   */
/*  of the default RNG stream.                                */
/*------------------------------------------------------------*/

// serial version: uses the current state of the global RNG:
int Evaluator::next_seed ( int seed ) {
  double seed_tmp = seed + 11.0 + RNG::rand()%298712;
  if ( seed_tmp > 1.0*INT_MAX )
    seed_tmp = RNG::rand()%179841;
  return static_cast<int>(floor(seed_tmp));
}

// version computed from the default stream without touching the global RNG:
int Evaluator::next_seed ( int           seed       ,
			   uint64_t      nb_draws   ,
			   RNG_Stream  & stream     ,
			   int         & nb_seed_draws ) {
  uint64_t pos = static_cast<uint64_t>(seed) + nb_draws;
  double seed_tmp = seed + 11.0 + stream.draw(pos+1)%298712;
  nb_seed_draws = 1;
  if ( seed_tmp > 1.0*INT_MAX ) {
    seed_tmp = stream.draw(pos+2)%179841;
    nb_seed_draws = 2;
  }
  return static_cast<int>(floor(seed_tmp));
}

/*------------------------------------------------------------*/
/*    set the global RNG in the state it would have after     */
/*    a serial replication with a given seed                  */
/*------------------------------------------------------------*/
void Evaluator::restore_RNG_state ( int seed, uint64_t nb_draws ) {
  RNG::set_seed ( seed );
  for ( uint64_t i = 0 ; i < nb_draws ; ++i )
    RNG::rand();
}

/*------------------------------------------------------------*/
/*       run one replication and store its results            */
/*------------------------------------------------------------*/
void Evaluator::run_replication ( int                  x_index  ,
				  int                  seed     ,
				  double               fidelity ,
				  Replication_Result & res        ) {

  res.seed     = seed;
  res.simc     = false;
  res.cnt      = false;
  res.err_msg.clear();

  res.status   = eval_x ( x_index, seed, fidelity, res.simc, res.cnt, res.err_msg, false );
  res.nb_draws = RNG::get_nb_draws();

  int nbo = _problem.get_nb_outputs();
  res.outputs.assign ( _outputs, _outputs + nbo );
  res.inter.clear();
  if ( _intermediate_outputs )
    res.inter.assign ( _intermediate_outputs, _intermediate_outputs + NB_INTERMEDIATE_OUTPUTS );
}

/*------------------------------------------------------------*/
/*   process the result of replication r (in order):          */
/*   update means/variances, apply the stop rule, displays    */
/*------------------------------------------------------------*/
/*   returns REP_CONTINUE, REP_STOP, or REP_FAIL              */
/*------------------------------------------------------------*/
int Evaluator::process_replication ( int                        r                    ,
				     double                     replications         ,
				     const Replication_Result & res                  ,
				     Replication_Stats        & st                   ,
				     bool                     & simulation_completed ,
				     bool                     & cnt_eval             ,
				     std::string              & err_msg              ,
				     bool                       verbose                ) {

  if ( verbose )
    _out << "\tRun #" << std::setw(3) << r+1 << " (seed=" << res.seed << ") ..." << std::flush;

  int nbo = _problem.get_nb_outputs();

  // set the outputs of the replication:
  reset_outputs(1e20);
  for ( int o = 0 ; o < nbo ; ++o )
    _outputs[o] = res.outputs[o];
  if ( _intermediate_outputs && !res.inter.empty() )
    for ( int o = 0 ; o < NB_INTERMEDIATE_OUTPUTS ; ++o )
      _intermediate_outputs[o] = res.inter[o];

  err_msg = res.err_msg;

  // blackbox evaluation has failed:
  if ( !res.status ) {
    reset_outputs(1e20);
    if ( verbose )
      _out << " Fail\n";
    if ( res.cnt )
      cnt_eval = true;
    if ( !res.simc )
      simulation_completed = false;
    return REP_FAIL;
  }

  if ( verbose ) {
    if ( !err_msg.empty() )
      _out << " [warning: " << err_msg << "] ";
    _out << "... outputs: ";
    display_outputs();
  }

  bool stop = (r>0);

  if ( replications > 1 )
    stop = false;

  double requested_prec = 1000.0;
  double P              = replications;

  // compute means and variances (loop on the outputs):
  for ( int o = 0; o < nbo; ++o ) {

    st.output_matrix[o].push_back(_outputs[o]);

    if ( r == 0 ) {

      for ( int oo = 0; oo < nbo; ++oo ) {
	st.means    [oo] = _outputs[oo];
	st.vars     [oo] = 1e20;
	st.delta_abs[oo] = 0.0;
	if ( _problem.is_stochastic(oo) ) {
	  if ( _outputs[oo] != 0.0 ) {
	    st.delta_abs[oo] = fabs(_outputs[oo]) / requested_prec;
	  }
	  else
	    st.delta_abs[oo] = 1.0 / requested_prec;
	}
      }
    }

    else {

      if  ( !compute_mean_var ( st.output_matrix[o], o, st.M[o], st.means[o], st.vars[o] ) ) {

	if ( verbose )
	  _out << " Fail\n";

	reset_outputs(1e20);

	std::ostringstream err;
	err << "problem with the computation of mean and coeff. of variation for output #" << o;
	err_msg = err.str();

	return REP_FAIL;
      }
    }

    if ( verbose && _problem.is_stochastic(o) )
      _out << "\t m" << o << "=" << st.means[o];

    // dynamic number of replications (dynamic stop rule):
    // ---------------------------------------------------
    if ( replications < 1.0 && r > 0 && _problem.is_stochastic(o) ) {

      // Review on Monte Carlo Simulation Stopping Rules: How Many Samples Are Really Enough?
      // DOI: 10.11128/sne.32.on.10591

      // rule1: Chebyshev inequality stopping Rule: disabled
      // rule2: Gauss-distribution stopping Rule

      // double rule1 = 1e20;
      double rule2 = 1e20;

      // if ( st.M[o] > 0 )
      //   rule1 = (1.0-P)-st.vars[o]/(st.M[o]*pow(st.delta_abs[o],2.0));
      if ( st.vars[o] > 0.0 )
	rule2 = (1.0-P)-2*compute_Phi ( -(sqrt(1.0*st.M[o])*st.delta_abs[o])/(sqrt(st.vars[o])) );

      // if ( rule1 < 0.0 || rule2 < 0.0 )
      if ( rule2 < 0.0 )
	stop = false;

      // display progress:
      if ( verbose ) {
	_out << " [Gauss-distr. rule: " << rule2 << " --> ";
	if ( stop )
	  _out << "yes(" << st.cnt_stop+1 << "/" << Replication_Stats::max_cnt_stop << ")";
	else
	  _out << "no";
	_out << "]";
      }
    }
  } // end of loop on the outputs

  if ( verbose )
    _out << std::endl;

  err_msg.clear();

  if ( res.cnt )
    cnt_eval = true;
  if ( !res.simc )
    simulation_completed = false;

  if ( stop ) {
    ++st.cnt_stop;
    if ( st.cnt_stop >= Replication_Stats::max_cnt_stop )
      return REP_STOP;
  }
  else
    st.cnt_stop = 0;

  return REP_CONTINUE;
}

/*------------------------------------------------------------*/
/*  multiple evaluations (replications with different seeds)  */
/*------------------------------------------------------------*/
bool Evaluator::eval_x ( int           x_index              ,
			 int           seed                 ,
			 double        fidelity             ,
			 double        replications         ,
			 bool        & simulation_completed ,
			 bool        & cnt_eval             ,
			 std::string & err_msg              ,
			 bool          verbose                ) {

  if ( !_problem.is_stochastic() ) {
    if ( replications != 1.0 ) {
      err_msg = "Number or replications != 1 for a deterministic instance";
      return false;
    }
    if ( seed != 0 ) {
      err_msg = "Seed != 0 for a deterministic instance";
      return false;
    }
  }

  if ( replications == 1.0 )
    return eval_x ( x_index, seed, fidelity, simulation_completed, cnt_eval, err_msg, verbose );

  reset_outputs(1e20);
  cnt_eval = simulation_completed = false;

  int i_rep = 50000; // max. number of replications with dynamic stop rule

  if ( is_int(replications) ) {
    i_rep = myround(replications);
    if ( i_rep <= 1 ) {
      err_msg = "Number or replications must be > 1";
      return false;
    }
  }
  else {
    if ( replications <= 0.0 || replications >= 1.0 ) {
      err_msg = "Replications parameter must be in ]0;1[";
      return false;
    }
  }

  if ( x_index < 0 || x_index >= static_cast<int>(_x.size()) ) {
    err_msg = "Evaluator::eval_x(): Bad input index";
    return false;
  }

  if ( verbose ) {
    _out << std::endl
	 << "Begin simulation of " << _problem.get_pb_id() << " for ";
    if ( _x.size() > 1 )
      _out << "point #" << x_index+1 << "/" << _x.size() << " = (";
    else
      _out << "x=( ";
    display_x ( x_index );
    _out <<  ") and ";
    if ( replications > 1 )
      _out << i_rep << " replications:";
    else
      _out << "variable number of replications with parameter=" << replications;
    _out << " ..." << std::endl;
  }

  simulation_completed = true;

  Replication_Stats st ( _problem.get_nb_outputs() );

  int rep_cnt = i_rep;
  int ret;

#ifdef USE_MPI
  if ( _use_mpi && mpi_size() > 1 )
    ret = replications_parallel ( x_index, seed, fidelity, replications, i_rep, st, rep_cnt,
				  simulation_completed, cnt_eval, err_msg, verbose );
  else
#endif
  {
    ret = REP_CONTINUE;

    /*----------------------------*/
    /*  main loop (replications)  */
    /*----------------------------*/
    for ( int r = 0 ; r < i_rep ; ++r ) {

      Replication_Result res;
      run_replication ( x_index, seed, fidelity, res );

      ret = process_replication ( r, replications, res, st, simulation_completed, cnt_eval, err_msg, verbose );

      if ( ret == REP_FAIL )
	break;

      // seed update:
      seed = next_seed ( seed );

      if ( ret == REP_STOP ) {
	rep_cnt = r+1;
	break;
      }
    } // end of main loop
  }

  if ( ret == REP_FAIL )
    return false;

  if ( verbose )
    _out << "... done (" << rep_cnt << " replications)" << std::endl;

  for ( int o = 0; o < _problem.get_nb_outputs(); ++o )
    _outputs[o] = st.means[o];

  return true;
}

#ifdef USE_MPI

/*------------------------------------------------------------*/
/*                     MPI helper functions                   */
/*------------------------------------------------------------*/
int Evaluator::mpi_size ( void ) {
  int flag = 0;
  MPI_Initialized ( &flag );
  if ( !flag )
    return 1;
  MPI_Finalized ( &flag );
  if ( flag )
    return 1;
  int size = 1;
  MPI_Comm_size ( MPI_COMM_WORLD, &size );
  return size;
}

namespace {

  template <class T> void pack ( std::vector<char> & buf, const T & v ) {
    const char * p = reinterpret_cast<const char *>(&v);
    buf.insert ( buf.end(), p, p + sizeof(T) );
  }

  template <class T> void unpack ( const char *& p, T & v ) {
    std::memcpy ( &v, p, sizeof(T) );
    p += sizeof(T);
  }

  void pack_result ( std::vector<char> & buf, const Replication_Result & res ) {
    pack ( buf, res.seed );
    pack ( buf, static_cast<int>(res.status) );
    pack ( buf, static_cast<int>(res.simc  ) );
    pack ( buf, static_cast<int>(res.cnt   ) );
    pack ( buf, res.nb_draws );
    pack ( buf, static_cast<int>(res.outputs.size()) );
    for ( size_t i = 0 ; i < res.outputs.size() ; ++i )
      pack ( buf, res.outputs[i] );
    pack ( buf, static_cast<int>(res.inter.size()) );
    for ( size_t i = 0 ; i < res.inter.size() ; ++i )
      pack ( buf, res.inter[i] );
    pack ( buf, static_cast<int>(res.err_msg.size()) );
    buf.insert ( buf.end(), res.err_msg.begin(), res.err_msg.end() );
  }

  void unpack_result ( const char * p, Replication_Result & res ) {
    int i, n;
    unpack ( p, res.seed );
    unpack ( p, i ); res.status = (i != 0);
    unpack ( p, i ); res.simc   = (i != 0);
    unpack ( p, i ); res.cnt    = (i != 0);
    unpack ( p, res.nb_draws );
    unpack ( p, n ); res.outputs.resize(n);
    for ( i = 0 ; i < n ; ++i )
      unpack ( p, res.outputs[i] );
    unpack ( p, n ); res.inter.resize(n);
    for ( i = 0 ; i < n ; ++i )
      unpack ( p, res.inter[i] );
    unpack ( p, n );
    res.err_msg.assign ( p, n );
  }
}

/*------------------------------------------------------------*/
/*             replications distributed with MPI              */
/*------------------------------------------------------------*/
/*                                                            */
/*  The seed of replication r+1 depends on the number of      */
/*  random draws done by replication r (nb_draws). This       */
/*  number is not known before replication r is completed,    */
/*  but it is usually the same for all replications of a      */
/*  given point. The replications are then done in batches    */
/*  of (at most) nb_procs replications:                       */
/*                                                            */
/*  1. the seed of the first replication of the batch is      */
/*     exact; the seeds of the following ones are predicted   */
/*     with the last observed nb_draws;                       */
/*  2. replication r+j is done by process j;                  */
/*  3. all results are shared between all processes, and      */
/*     each process processes them in order exactly like the  */
/*     serial version; a result is accepted only if its seed  */
/*     is equal to the exact seed computed from the actual    */
/*     nb_draws of the previous replication. Otherwise the    */
/*     rest of the batch is discarded and a new batch starts  */
/*     with the exact seed.                                   */
/*                                                            */
/*  The first batch contains one replication (nb_draws is     */
/*  unknown). The results, and the final state of the global  */
/*  RNG, are identical to the serial version.                 */
/*  All processes take part, in the same order, so the MPI    */
/*  collective operations match.                              */
/*------------------------------------------------------------*/
int Evaluator::replications_parallel ( int                 x_index              ,
				       int                 seed                 ,
				       double              fidelity             ,
				       double              replications         ,
				       int                 i_rep                ,
				       Replication_Stats & st                   ,
				       int               & rep_cnt              ,
				       bool              & simulation_completed ,
				       bool              & cnt_eval             ,
				       std::string       & err_msg              ,
				       bool                verbose                ) {

  int rank, nb_procs;
  MPI_Comm_rank ( MPI_COMM_WORLD, &rank     );
  MPI_Comm_size ( MPI_COMM_WORLD, &nb_procs );

  RNG_Stream stream;

  int      r        = 0;     // index of the next replication to process
  int      seed_r   = seed;  // exact seed of replication r
  uint64_t k_est    = 0;     // estimated number of draws per replication
  bool     k_known  = false;
  int      nb_seed_draws;

  std::vector<int>                seeds, seed_draws;
  std::vector<Replication_Result> results;
  std::vector<int>                sizes(nb_procs), displs(nb_procs);
  std::vector<char>               sendbuf, recvbuf;

  while ( r < i_rep ) {

    // batch size:
    int B = k_known ? std::min ( nb_procs, i_rep - r ) : 1;

    // predicted seeds:
    // (seed_draws[j]: number of draws used to obtain seeds[j] from seeds[j-1])
    seeds.resize(B);
    seed_draws.resize(B);
    seeds[0]      = seed_r;
    seed_draws[0] = 0;
    for ( int j = 1 ; j < B ; ++j )
      seeds[j] = next_seed ( seeds[j-1], k_est, stream, seed_draws[j] );

    // replication done by this process:
    sendbuf.clear();
    if ( rank < B ) {
      Replication_Result res;
      run_replication ( x_index, seeds[rank], fidelity, res );
      pack_result ( sendbuf, res );
    }

    // share all results:
    int my_size = static_cast<int>(sendbuf.size());
    MPI_Allgather ( &my_size, 1, MPI_INT, &sizes[0], 1, MPI_INT, MPI_COMM_WORLD );
    int total = 0;
    for ( int p = 0 ; p < nb_procs ; ++p ) {
      displs[p] = total;
      total    += sizes[p];
    }
    recvbuf.resize ( std::max(total,1) );
    MPI_Allgatherv ( sendbuf.empty() ? NULL : &sendbuf[0], my_size, MPI_CHAR,
		     &recvbuf[0], &sizes[0], &displs[0], MPI_CHAR, MPI_COMM_WORLD );

    results.resize(B);
    for ( int j = 0 ; j < B ; ++j )
      unpack_result ( &recvbuf[displs[j]], results[j] );

    // process the results in order:
    for ( int j = 0 ; j < B ; ++j ) {

      const Replication_Result & res = results[j];

      int ret = process_replication ( r, replications, res, st, simulation_completed, cnt_eval, err_msg, verbose );

      if ( ret == REP_FAIL ) {
	// serial state: no seed update after a failure:
	restore_RNG_state ( res.seed, res.nb_draws );
	return REP_FAIL;
      }

      // exact seed of the next replication:
      int next;
      if ( j+1 < B && res.nb_draws == k_est ) {
	// the prediction was based on the right number of draws:
	next          = seeds     [j+1];
	nb_seed_draws = seed_draws[j+1];
      }
      else
	next = next_seed ( res.seed, res.nb_draws, stream, nb_seed_draws );

      ++r;

      if ( ret == REP_STOP || r == i_rep ) {
	// serial state: the seed update has been done after the last replication:
	restore_RNG_state ( res.seed, res.nb_draws + nb_seed_draws );
	if ( ret == REP_STOP )
	  rep_cnt = r;
	return ret;
      }

      k_est   = res.nb_draws;
      k_known = true;
      seed_r  = next;

      // the next result was computed with a wrong seed: discard the rest of the batch:
      if ( j+1 < B && seeds[j+1] != next )
	break;
    }
  }

  return REP_CONTINUE;
}

#endif

/*---------------------------------------------*/
/*   one evaluation (interface to simulator)   */
/*---------------------------------------------*/
bool Evaluator::eval_x ( int           x_index              ,
			 int           seed                 ,
			 double        fidelity             ,
			 bool        & simulation_completed ,
			 bool        & cnt_eval             ,
			 std::string & err_msg              ,
			 bool          verbose                ) {

  reset_outputs(1e20);
  
  RNG::set_seed(seed);
  
  simulation_completed = cnt_eval = false;

  if ( x_index < 0 || x_index >= static_cast<int>(_x.size()) ) {
    err_msg = "Evaluator::eval_x(): Bad input index";
    return false;
  }
  
  bool status = true;
  err_msg.clear();
  
  try { 
     
    Scenario scenario ( _problem.get_pb_id(), fidelity );
   
    cnt_eval = scenario.set_x ( _x[x_index] );

    if ( verbose ) {
      _out << std::endl
	   << "Begin simulation of " << _problem.get_pb_id() << " for ";
      if ( _x.size() > 1 )
	_out << "point #" << x_index+1 << "/" << _x.size() << " = (";
      else
	_out << "x=( ";
      display_x ( x_index );
      _out <<  ") ..." << std::endl;
    }

    simulation_completed = scenario.simulate ( fidelity, _outputs , _intermediate_outputs, cnt_eval );

    if ( verbose )
      _out << "... done" << std::endl;
  }

  catch ( const std::invalid_argument & e ) {
    // problem with simulation (e.g. bad input): Simulation cannot be used by solver;
    // error message must be printed since outputs are not displayed.     
    err_msg = e.what();   
    status  = false;
  }
  // (controlled) problem with the simulation (e.g. a priori constraint violated):
  // Simulation should be usable by solver;
  // Some of the outputs are displayed with 1e20 values.
  // Simulation_completed may be equal to 'false' but since some outputs are valid,
  // the simulation can still be used by a solver: 'return 0' is then appropriate.
  catch ( const Simulation_Interruption & e ) {
    err_msg = e.what();
    status  = true;
  }
  catch (...) {
    err_msg = "Error: simulation was interrupted for an unknown reason";
    status  = false;
  }

  return status;
}

/*-------------------------------------------------------*/
/*           reset all outputs to a specific value       */
/*-------------------------------------------------------*/
void Evaluator::reset_outputs ( double v ) {
  int i;
  for ( i = 0; i < _problem.get_nb_outputs(); ++i )
    _outputs[i] = v;
  if ( _intermediate_outputs ) {
    delete [] _intermediate_outputs;
    _intermediate_outputs = NULL;
  }
  if ( _problem.get_pb_id() == "MINCOST_UNCONSTRAINED" ) {
    _intermediate_outputs = new double[NB_INTERMEDIATE_OUTPUTS];
    for ( i = 0; i < NB_INTERMEDIATE_OUTPUTS; ++i )
      _intermediate_outputs[i] = v;
  }
}
  
/*--------------------------------------------------------*/
/*                      display outputs                   */
/*  (each output is displayed with a specific precision)  */
/*--------------------------------------------------------*/
void Evaluator::display_outputs ( void ) const {
 
  const std::string pb_id = _problem.get_pb_id();
 
  // solar 1:
  if ( pb_id == "MAXNRG_H1" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << std::setprecision(10) << _outputs[1] << " " // New in Version 0.4.2
	 << std::setprecision(12) << _outputs[2] << " "
	 << _outputs[3] << " "
	 << _outputs[4] << " "
	 << _outputs[5] << std::setprecision(12);
  
  // solar 2:
  else if ( pb_id == "MINSURF_H1" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << _outputs[1] << " "
	 << _outputs[2] << " "
	 << _outputs[3] << " "
	 << _outputs[4] << " "
	 << _outputs[5] << " "
	 << _outputs[6] << " "
	 << _outputs[7] << " "
	 << std::setprecision( 8) << _outputs[ 8] << " "
	 << std::setprecision( 8) << _outputs[ 9] << " "
         // << std::setprecision( 8) << _outputs[10] << " " c10 removed in version 0.5.4
	 << std::setprecision(12) << _outputs[10] << " "
	 << _outputs[11] << " "
	 << _outputs[12] << std::setprecision(12);

  // solar 3:
  else if ( pb_id == "MINCOST_C1" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << _outputs[1] << " "
	 << _outputs[2] << " "
	 << _outputs[3] << " "
	 << _outputs[4] << " "
	 << _outputs[5] << " "
	 << _outputs[6] << " "
	 << std::setprecision( 8) << _outputs[7] << " "
	 << std::setprecision( 8) << _outputs[8] << " "
	 << std::setprecision( 8) << _outputs[9] << " "
	 << std::setprecision(12) << _outputs[10] << " "
	 << _outputs[11] << " "
	 << _outputs[12] << " "
	 << std::setprecision(10) << _outputs[13]
	 << std::setprecision(12);
  
  // solar 4:
  else if ( pb_id == "MINCOST_C2" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << _outputs[1] << " "
	 << _outputs[2] << " "
	 << _outputs[3] << " "
	 << _outputs[4] << " "
	 << _outputs[5] << " "
	 << _outputs[6] << " "
	 << std::setprecision( 8) << _outputs[7] << " "
	 << std::setprecision( 8) << _outputs[8] << " "
	 << std::setprecision( 8) << _outputs[9] << " "
	 << std::setprecision(12) << _outputs[10] << " "
	 << _outputs[11] << " "
	 << _outputs[12] << " "
	 << std::setprecision(10) << _outputs[13] << " "
	 << std::setprecision(12) << _outputs[14] << " "
	 << _outputs[15] << " "
	 << _outputs[16] << std::setprecision(12);

  // solar 5:
  else if ( pb_id == "MAXCOMP_HTF1" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << std::setprecision(11) << _outputs[1] << " " // New in Version 0.4.2
	 << std::setprecision(12) << _outputs[2] << " "
	 << std::setprecision( 8) << _outputs[3] << " "
	 << std::setprecision( 8) << _outputs[4] << " "
	 << std::setprecision( 8) << _outputs[5] << " "
	 << std::setprecision(12) << _outputs[6] << " "
	 << _outputs[7] << " "
	 << _outputs[8] << " "
	 << std::setprecision(10) << _outputs[ 9] << " "
	 << std::setprecision(12) << _outputs[10] << " "
	 << _outputs[11] << " "
	 << _outputs[12] << std::setprecision(12);
  
  // solar 6:
  else if ( pb_id == "MINCOST_TS" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << _outputs[1] << " "
	 << _outputs[2] << " "
	 << std::setprecision( 8) << _outputs[3] << " "
	 << std::setprecision( 8) << _outputs[4] << " "
	 << std::setprecision(12) << _outputs[5] << " "
	 << std::setprecision(10) << _outputs[6]
	 << std::setprecision(12);
  
  // solar 7:
  else if ( pb_id == "MAXEFF_RE" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << _outputs[1] << " "
	 << _outputs[2] << " "
	 << _outputs[3] << " "
	 << _outputs[4] << " "
	 << _outputs[5] << " "
	 << std::setprecision(10) << _outputs[6]
	 << std::setprecision(12);
  
  // solar 8:
  else if ( pb_id == "MAXHF_MINCOST" )
    _out << std::setprecision(12) << _outputs[0] << " "
	 << _outputs[1] << " "
	 << _outputs[2] << " "
	 << _outputs[3] << " "
	 << _outputs[4] << " "
	 << _outputs[5] << " "
	 << _outputs[6] << " "
	 << _outputs[7] << " " 
	 << _outputs[8] << " "
	 << _outputs[9] << " "
	 << std::setprecision(10) << _outputs[10]
	 << std::setprecision(12);
  
  // solar 9:
  else if ( pb_id == "MAXNRG_MINPAR" )
    _out << std::setprecision(12) << _outputs[ 0] << " "
	 << std::setprecision(10) << _outputs[ 1] << " " // New in Version 0.4.2
	 << std::setprecision(12) << _outputs[ 2] << " "
	 << _outputs[ 3] << " "
	 << _outputs[ 4] << " "
	 << _outputs[ 5] << " "
	 << _outputs[ 6] << " "
	 << _outputs[ 7] << " "
	 << _outputs[ 8] << " "
	 << std::setprecision( 9) << _outputs[ 9] << " " // New in Version 0.4.2
	 << std::setprecision(10) << _outputs[10] << " " // New in Version 0.4.2
	 << std::setprecision(12) << _outputs[11] << " "
	 << _outputs[12] << " "
	 << _outputs[13] << " "
	 << _outputs[14] << " "
	 << std::setprecision( 9) << _outputs[15] << " " // New in Version 0.6.1
	 << std::setprecision(12) << _outputs[16] << " "
	 << _outputs[17] << " "
	 << _outputs[18] << std::setprecision(12);

  // solar 10:
  else if ( pb_id == "MINCOST_UNCONSTRAINED" )
    _out << std::setprecision(8) << _outputs[0];
}

void Evaluator::display_intermediate_outputs ( void ) const {
 
  // solar 10:
  if ( _problem.get_pb_id() == "MINCOST_UNCONSTRAINED" ) {
    _out << std::setprecision(12) << _intermediate_outputs[0] << " "
	 << _intermediate_outputs[1] << " "
	 << _intermediate_outputs[2] << " "
	 << std::setprecision( 8) << _intermediate_outputs[3] << " "
	 << std::setprecision( 8) << _intermediate_outputs[4] << " "
	 << std::setprecision(12) << _intermediate_outputs[5] << " "
	 << std::setprecision(10) << _intermediate_outputs[6]
	 << std::setprecision(12);
  }
}
