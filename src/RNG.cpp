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
#include "RNG.hpp"


// Default values for the provided number seed:
SOLAR_THREAD_LOCAL int RNG::_s = 0;

SOLAR_THREAD_LOCAL uint64_t RNG::_nb_draws = 0;


uint32_t RNG::x_def = 123456789;
uint32_t RNG::y_def = 362436069;
uint32_t RNG::z_def = 521288629;
SOLAR_THREAD_LOCAL uint32_t RNG::_x = 123456789; // = x_def
SOLAR_THREAD_LOCAL uint32_t RNG::_y = 362436069; // = y_def
SOLAR_THREAD_LOCAL uint32_t RNG::_z = 521288629; // = z_def

int RNG::get_pid ( void ) {
#ifdef _MSC_VER
  return _getpid();
#else
  return getpid();
#endif
}

void RNG::set_seed ( int s ) {
  
  if( s<=INT_MAX && s>=0 )
    _s=s;
  else
    throw std::invalid_argument ( "RNG::set_seed(): invalid seed. Seed should be in [0,INT_MAX]" );
  RNG::reset_private_seed_to_default();
  for ( int i = 0 ; i < _s ; i++)
    RNG::rand();
  _nb_draws = 0;
}

// http://madrabbit.org/~ray/code/xorshf96.c //period 2^96-1
uint32_t RNG::rand ( void ) {
  ++_nb_draws;
  return RNG::next ( _x, _y, _z );
}

/*----------------------------------------------------------*/
/*  RNG_Stream: p-th draw of the default stream (p>=1)      */
/*----------------------------------------------------------*/
uint32_t RNG_Stream::draw ( uint64_t p ) {

  if ( p == 0 )
    throw std::invalid_argument ( "RNG_Stream::draw(): position must be >= 1" );

  // going backward: restart from the default state:
  if ( p < _pos )
    reset();

  while ( _pos < p ) {
    _last = RNG::next ( _x, _y, _z );
    ++_pos;
  }
  
  return _last;
}
