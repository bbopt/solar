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

/*-------------------------------------------------------------------------------*/
/*  Storage of the variables that are modified during a simulation and that are  */
/*  not members of an object (static members and global variables).              */
/*  With OpenMP, the replications are run simultaneously by several threads:     */
/*  each thread must have its own copy of these variables.                       */
/*  Without OpenMP, nothing changes (the code remains C++98).                    */
/*-------------------------------------------------------------------------------*/
#ifndef __THREAD_LOCAL__
#define __THREAD_LOCAL__

#ifdef _OPENMP
#define SOLAR_THREAD_LOCAL thread_local
#else
#define SOLAR_THREAD_LOCAL
#endif

#endif
