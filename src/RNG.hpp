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

/*-----------------------------------------------*/
/*  RNG class imported from NOMAD                */
/*-----------------------------------------------*/
#ifndef __RNG__
#define __RNG__

#include <cmath>
#include <stdexcept>
#include <climits>

// use of 'access' or '_access', and getpid() or _getpid():
#ifdef _MSC_VER
#include <io.h>
#include <process.h>
#else
#include <unistd.h>
#endif

#if !defined(UINT32_MAX)
typedef unsigned int uint32_t;
#define UINT32_MAX    0xffffffff
#endif

#include <stdint.h>
#include "ThreadLocal.hpp"

class RNG {

  friend class RNG_Stream;

private:
  
  // default state (shared) and current state (one per thread with OpenMP):
  static uint32_t x_def,y_def,z_def;
  static SOLAR_THREAD_LOCAL uint32_t _x,_y,_z;
  static SOLAR_THREAD_LOCAL int _s;

  // number of draws since the last call to set_seed():
  static SOLAR_THREAD_LOCAL uint64_t _nb_draws;

  // one step of the xorshf96 generator:
  static uint32_t next ( uint32_t & x, uint32_t & y, uint32_t & z ) {
    uint32_t t;
    x ^= x << 16;
    x ^= x >> 5;
    x ^= x << 1;
    t = x;
    x = y;
    y = z;
    z = t ^ x ^ y;
    return z;
  }

  // reset seed to its default value:
  static void reset_private_seed_to_default ( void ) {
    _x=x_def;
    _y=y_def;
    _z=z_def;
  }
  
public:  
  
  static int  get_seed ( void ) { return static_cast<int>(_s); }
  static void set_seed ( int s );
  static int  get_pid  ( void );

  static uint32_t rand ( void );
  static double   rand ( double a, double b) { return a+((b-a)*RNG::rand())/UINT32_MAX; }

  // number of draws since the last call to set_seed():
  static uint64_t get_nb_draws ( void ) { return _nb_draws; }

};

/*-----------------------------------------------------------------*/
/*  Independent walker over the default RNG stream                  */
/*  (does not modify the state of the global RNG)                   */
/*-----------------------------------------------------------------*/
/*  draw(p) returns the p-th number (p>=1) produced by the global   */
/*  generator from its default state, i.e. after set_seed(s) the    */
/*  next call to RNG::rand() returns draw(s+1).                     */
/*  Successive calls with increasing positions are incremental.     */
/*-----------------------------------------------------------------*/
class RNG_Stream {

private:

  uint32_t _x, _y, _z;
  uint64_t _pos;  // number of draws already done from the default state
  uint32_t _last; // value of the last draw

public:

  RNG_Stream ( void ) { reset(); }

  void reset ( void ) {
    _x    = RNG::x_def;
    _y    = RNG::y_def;
    _z    = RNG::z_def;
    _pos  = 0;
    _last = 0;
  }

  uint32_t draw ( uint64_t p );
};

#endif
