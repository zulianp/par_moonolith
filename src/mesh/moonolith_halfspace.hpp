#ifndef MOONOLITH_HALF_SPACE_HPP
#define MOONOLITH_HALF_SPACE_HPP

#include "opencl_adapter.hpp"
#include "moonolith_line.hpp"
#include "moonolith_plane.hpp"
#include "moonolith_polyhedron.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_geo_algebra.hpp"

#include <vector>
#include <cassert>
#include <iostream>

namespace moonolith {

	template<typename T, int Dim>
	class HalfSpace {
	public:
		using Point  = moonolith::Vector<T, Dim>;
		using Vector = moonolith::Vector<T, Dim>;

		static const short INSIDE = 1;
		static const short ON_PLANE = 2;
		static const short OUTSIDE = 0;

		//negative is inside the half space
		inline T signed_dist(const Point &q) const
		{
			return dot(n, q) - d;
		}

		inline bool on_plane(const Point &p, const T tol) const
		{
			return std::abs(signed_dist(p)) < tol;
		}

		inline bool intersect_plane(
			const Point &ray_origin,
			const Vector &ray_dir,
			Vector &intersection,
			const T tol) const
		{
			return intersect_plane(ray_origin, ray_dir, signed_dist(ray_origin), intersection, tol);
		}

		inline bool intersect_plane(
			const Point &ray_origin,
			const Vector &ray_dir,
			const T &distance,
			Vector &intersection,
			const T tol) const
		{
			const T cos_angle = -(dot(ray_dir, n));

			if(fabs(cos_angle) < tol) {
				//coplanar
				return false;
			} 

			const T delta = distance/cos_angle;
			
			intersection = ray_dir;
			intersection *= delta;
			intersection += ray_origin;
			return true;
		}

		void describe(std::ostream &os) const
		{
			for(int i = 0; i < Dim; ++i) {
				os << n[i] << " ";
			}

			os << " | " << d << "\n";
		}


		Vector n;
		T d;
	};

	template<typename T, int Dim>
	class IntersectLineWithHalfSpace {
	public:
		using HalfSpace = moonolith::HalfSpace<T, Dim>;
		using Line      = moonolith::Line<T, Dim>;
		using Plane     = moonolith::Plane<T, Dim>;
		using Vector    = typename HalfSpace::Vector;

		static const short INSIDE          = 3;
		static const short ON_BOUNDARY     = 4;
		static const short NO_INTERSECTION = 0;
		static const short SEGMENT_FROM_POINT_0 = 1;
		static const short SEGMENT_FROM_POINT_1 = 2;

	private:
		using IsectLinePlane = moonolith::IntersectLineWithPlane<T, Dim>;

	public:

		bool apply(const Line &line, const HalfSpace &half_space, Line &result, const T &tol = 1e-10)
		{
			auto d0 = half_space.signed_dist(line.p0);
			auto d1 = half_space.signed_dist(line.p1);

			if(std::signbit(d0) && std::signbit(d1)) {
			//inside half-space 
				result = line;
				return 3;
			}

			if(!std::signbit(d0) && !std::signbit(d1)) {
				if(d0 > tol || d1 > tol) {
				//no intersection or point intersection
					return 0;
				}
			}

			if(approxeq(d0, 0., tol) && approxeq(d1, 0., tol)) {
			//aligned with half-space boundary
				result = line;
				return 4;
			}

			Plane plane;
			plane.n = half_space.n;
			plane.p = half_space.n * half_space.d;

			T t = 0.;
			auto code = isect_line_plane.apply(line, plane, t, tol);

			if(code == IsectLinePlane::COPLANAR) {
				//line is collinear
				assert(false);
			}

			//no actual intersection with segment
			if(code == IsectLinePlane::OUTSIDE) {
				if(d0 <= tol || d1 <= tol) {
					result = line;
					return INSIDE;
				} else {
					return NO_INTERSECTION;
				}
			}

			assert(t >= -tol);
			assert(t <= 1. + tol);

			auto u = line.p1 - line.p0;

			if(d0 < d1) {
				result.p0 = line.p0;
				result.p1 = line.p0 + t * u;
				return SEGMENT_FROM_POINT_0;
			} else {
				result.p0 = line.p0 + t * u;
				result.p1 = line.p1;
				return SEGMENT_FROM_POINT_1;
			}
		}

	private:
		IsectLinePlane isect_line_plane;
	};

	const static short TO_BE_REMOVED = -1;
	const static short TO_BE_INTERSECTED = -2;
	const static short TO_BE_KEPT = 0;

	template<typename T>
	class IntersectPolyhedronWithHalfSpace {
	public:
		using HalfSpace  = moonolith::HalfSpace<T, 3>;
		using Polyhedron = moonolith::Polyhedron<T>;
		using Vector = typename Polyhedron::Vector;
		using Point  = typename Polyhedron::Point;

		const static short NOT_INTERSECTED        = 0;
		const static short INTERSECTED            = 1;
		const static short CONTAINED_USE_ORIGINAL = 2;
		const static short ERROR_IN_ALGORITHM     = -3;

	private:
	
	public:

		void clear()
		{
			pp_distance.clear();
			node_query.clear();
			element_query.clear();
			map.clear();
			cut_face.clear();
			mutated_face.clear();
			edge_map.clear();
		}

		short apply(
			const HalfSpace &h,
			const Polyhedron &in,
			const Storage<Vector> &in_normals,
			Polyhedron &out,
			Storage<Vector> &out_normals,
			const T tol = 1e-10)
		{
			//clean-up
			clear();
			out.clear();

			static const Integer n_dims = 3;
			const auto in_n_points   = in.n_nodes();
			const auto in_n_elements = in.n_elements();

			//////////////////////////////////////////NODES/////////////////////////////////////////////////
			///////////////////////////////////////////////////////////////////////////////////////////////
			
			pp_distance.reserve(in_n_points);

			std::for_each(in.points.begin(), in.points.end(), [this, &h](const Point &p) {
				pp_distance.push_back(h.signed_dist(p));
			});

			assert(!pp_distance.empty());

			const T min_dist = *std::min_element(std::begin(pp_distance), std::end(pp_distance));
			const T max_dist = *std::max_element(std::begin(pp_distance), std::end(pp_distance));

			if(min_dist >= -tol*100) {
				return NOT_INTERSECTED;
			}

			if(max_dist <=  tol*100) {
				return CONTAINED_USE_ORIGINAL;
			}

			

			node_query.resize(in_n_points);

			std::size_t n_points_to_remove = 0;
			for(std::size_t node = 0; node < in_n_points; ++node) {
				if(pp_distance[node] > tol) {
					++n_points_to_remove;
					node_query[node] = HalfSpace::OUTSIDE;
				} else {
					if(pp_distance[node] < -tol) {
						node_query[node] = HalfSpace::INSIDE;
					} else {
						node_query[node] = HalfSpace::ON_PLANE;
					}
				}
			}

			///////////////////////////////////////////////////////////////////////////////////////////////
			/////////////////////////////////////////////ELEMENTS/////////////////////////////////////////
			///////////////////////////////////////////////////////////////////////////////////////////////

			map.resize(in_n_points);

			std::size_t out_n_nodes = 0;
			for(std::size_t node = 0; node < in_n_points; ++node) {
				map[node] = (node_query[node] == HalfSpace::OUTSIDE)? -1 : (out_n_nodes++);
			}

			for(Integer i = 0; i < in_n_points; ++i) {
				if(map[i] >= 0) {
					out.points.push_back(in.points[i]);
				}
			}


			element_query.resize(in_n_elements);
			std::fill(std::begin(element_query), std::end(element_query), TO_BE_KEPT);

			// out.points.resize(out_n_nodes); //Is it needed?

			Integer n_elements_to_be_removed = 0;
			for(Integer e = 0; e < in_n_elements; ++e) {
				const Integer e_begin   = in.el_ptr[e];
				const Integer e_end     = in.el_ptr[e+1];
				const Integer e_n_nodes = e_end - e_begin;

				const auto &n_e = in_normals[e];

				const T element_plane_angle = dot(h.n, n_e);

				if(std::abs(element_plane_angle-1.) < tol) {
					//coplanar

					const auto v0 = in.el_index[e_begin];
					const T plane_to_plane_dist = pp_distance[v0]; 

					if(plane_to_plane_dist <= tol) {
						assert(false);
						std::cerr << ("coplanar faces should have been handled already but ok...") << std::endl;
						return CONTAINED_USE_ORIGINAL;
					} else {
						element_query[e] = TO_BE_REMOVED;
						++n_elements_to_be_removed;
						continue;
					}
				}

				Integer n_outside_nodes = 0;
				Integer n_on_plane_nodes = 0;

				for(Integer k = e_begin; k != e_end; ++k) {
					const Integer node_k   = in.el_index[k];
					const Integer node_kp1 = (k+1 == e_end)? in.el_index[e_begin] : in.el_index[k+1];

					const Integer nq_k   = node_query[node_k];
					const Integer nq_kp1 = node_query[node_kp1];

					n_outside_nodes  += nq_k == HalfSpace::OUTSIDE || ( nq_k == HalfSpace::ON_PLANE && nq_kp1 != HalfSpace::INSIDE );
					n_on_plane_nodes += nq_k == HalfSpace::ON_PLANE;
				}

				if(n_on_plane_nodes == e_n_nodes) {
					element_query[e] = TO_BE_KEPT;
				} else if(n_outside_nodes == e_n_nodes) {
					element_query[e] = TO_BE_REMOVED;
				} else {
					element_query[e] = TO_BE_INTERSECTED;
				}
			}

			///////////////////////////////////////////////////////////////////////////////////////////////
			/////////////////////////////////////////////INTERSECTIONS/////////////////////////////////////////
			///////////////////////////////////////////////////////////////////////////////////////////////

			for(Integer i = 0; i < in_n_points; ++i) {
				if(node_query[i] == HalfSpace::ON_PLANE) {
					cut_face.push_back( map[i] );
				}
			}

			const auto size_edge_mat = symmetric_matrix_n_entries(in_n_points);
			edge_map.resize(size_edge_mat);
			std::fill(std::begin(edge_map), std::end(edge_map), -1);

			for(Integer e = 0; e < in_n_elements; ++e) {
				const Integer e_begin   = in.el_ptr[e];
				const Integer e_end     = in.el_ptr[e+1];
				const Integer e_n_nodes = e_end - e_begin;

				

				switch(element_query[e]) {
					case TO_BE_KEPT:
					{

						// face is kept in its entirety, only offsetting node ids
						const Integer offset = out.el_ptr.back();

						for(Integer k = e_begin; k != e_end; ++k) {
							const auto idx = map[in.el_index[k]]; assert(idx >= 0);
							out.el_index.push_back(idx);
						}

						out_normals.push_back(in_normals[e]);
						out.el_ptr.push_back(offset + e_n_nodes);
						break;
					}

					case TO_BE_INTERSECTED:
					{
						mutated_face.clear();
						const Integer first = in.el_index[e_begin];
						
						if(node_query[first] != HalfSpace::OUTSIDE) {
							assert(map[first] >= 0); // "half_space_cut: inconsistent state, INVALID_INDEX instead of node index");
							mutated_face.push_back(map[first]);
						}

						for(Integer k = e_begin; k != e_end; ++k) {
							const Integer vk 	= in.el_index[k];
							const bool is_first = k + 1 == e_end;
							const Integer vkp1 = is_first? in.el_index[e_begin] : in.el_index[k+1];

							const T dk 	 = pp_distance[vk];
							const T dkp1 = pp_distance[vkp1];

							const bool on_plane = node_query[vk] == HalfSpace::ON_PLANE || node_query[vkp1] == HalfSpace::ON_PLANE;

							if( !on_plane && std::signbit(dk) != std::signbit(dkp1) ) {
								const Integer edge_index = symmetric_matrix_index(vk, vkp1);
								Integer new_node = edge_map[edge_index];

								if(new_node == -1) {
									new_node = out.points.size();
									edge_map[edge_index] = new_node;	

									Vector dir = normalize(in.points[vk] - in.points[vkp1]);


									out.points.emplace_back();

									Vector &isect = out.points.back();

									const bool ok = h.intersect_plane(
										in.points[vk],
										dir, 
										pp_distance[vk],
										isect,
										tol
									);

									assert(ok); (void) ok;
									assert( h.on_plane(out.points.back(), tol) ); 
									
									cut_face.push_back(new_node);
								}

								mutated_face.push_back(new_node);
							} 
							
							if(node_query[vkp1] != HalfSpace::OUTSIDE && !is_first) {
								assert(map[vkp1] >= 0);
								mutated_face.push_back(map[vkp1]);
							}
						}

						auto n_nodes_in_mutated_face = mutated_face.size();
						if(n_nodes_in_mutated_face >= 3) {
							const Integer offset = out.el_ptr.back();

							for(std::size_t i = 0; i < n_nodes_in_mutated_face; ++i) {
								assert(mutated_face[i] >= 0);
								out.el_index.push_back(mutated_face[i]);
							}

							out_normals.push_back(in_normals[e]);
							out.el_ptr.push_back(offset + n_nodes_in_mutated_face);

						} else {
							std::cerr << ("half_space_cut: degenerate face") << std::endl;
						}

						break;
					}

					case TO_BE_REMOVED: { 
						break; 
					}
					
					default: { break; }
				}
			}

		
			const Integer out_el_offset = out.el_ptr.back();

			auto n_nodes_in_cut_face = cut_face.size();
			for(Integer i = 0; i < n_nodes_in_cut_face; ++i) {
				out.el_index.push_back(cut_face[i]);
			}

			out_normals.push_back(h.n);

			if(n_nodes_in_cut_face < 3 && n_nodes_in_cut_face >= 0) {
				assert(false); //REMOVE ME
				return INTERSECTED;
			}

			// if(!sorted(
			if(!sort_polygon.apply(
				out.points,
				h.n,
				&out.el_index[ out.el_ptr.back() ],	
				n_nodes_in_cut_face
			)) {
				assert(false); //REMOVE ME
				return NOT_INTERSECTED;
			}

			out.el_ptr.push_back(out_el_offset + n_nodes_in_cut_face);
			assert( out.valid() );
			return INTERSECTED;
		}

	private:
		Storage<T> pp_distance;
		Storage<short> node_query;
		Storage<short> element_query;
		Storage<Integer> map;
		Storage<Integer> cut_face;
		Storage<Integer> mutated_face;
		Storage<Integer> edge_map;

		SortPolygon<T, Integer> sort_polygon;
	};

	template<typename T>
	short intersect_convex_polyhedra_with_halfspace(
			const Polyhedron<T> &in,
			const HalfSpace<T, 3> &h,
			Polyhedron<T> &out,
			const T tol = 1e-10)
	{

		Storage<Vector<T, 3>> in_normals, out_normals;
		in.normals(in_normals);
		return IntersectPolyhedronWithHalfSpace<T>().apply(h, in, in_normals, out, out_normals);
	}

}

#endif //MOONOLITH_HALF_SPACE_HPP
