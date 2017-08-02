#ifndef MOONOLITH_MAP_SPARSE_MATRIX_HPP
#define MOONOLITH_MAP_SPARSE_MATRIX_HPP

#include "moonolith_forward_declarations.hpp"
#include "moonolith_redistribute.hpp"

#include <map>
#include <cmath>

namespace express {
	template<typename _Real>
	class SparseMatrix : public Serializable {
	public:
		typedef _Real Real;

	private:
		typedef std::pair<Integer, Integer> IntPair;
		typedef std::map<IntPair, Real> Map;

		Map data_;
		Integer rows_, cols_, local_rows_, local_cols_;
		Communicator comm_;

		typedef typename Map::const_iterator ConstMapIter;
		typedef typename Map::iterator MapIter;

	public:

		SparseMatrix(const Communicator &comm = Communicator())
		: comm_(comm), 
		data_(), 
		rows_(0), 
		cols_(0), 
		local_rows_(0),  
		local_cols_(0)
		{}

		inline Integer rows() const { return rows_; }
		inline Integer cols() const { return cols_; }

		inline Integer local_rows() const { return local_rows_; }
		inline Integer local_cols() const { return local_cols_; }

		inline Integer n_local_entries() const { return data_.size(); }

		// distribution is long rows() + 1
		bool finalize(const InsertMode &insert_mode, 
			const std::vector<Integer> &distribution) 
		{
			local_rows_ = distribution[comm_.rank() + 1];
			Redistribute<SparseMatrix> redist(comm_);
			return redist.apply(distribution, *this, insert_mode);
		}

		inline void resize(
			const Integer rows, 
			const Integer cols, 
			const Integer local_rows, 
			const Integer local_cols)
		{
			set_size(rows, cols, local_rows, local_cols);
			data_.clear();
		}

		inline void set_size(
			const Integer rows, 
			const Integer cols, 
			const Integer local_rows, 
			const Integer local_cols)
		{
			rows_ = rows;
			cols_ = cols;

			local_rows_ = local_rows;
			local_cols_ = local_cols;
		}

		inline void clear() { data_.clear(); }
		
		inline void nullify()
		{
			set_size(0, 0, 0, 0);
			clear();
		}

		void finalize_structure()
		{
			for(ConstMapIter it = data_.begin(); it != data_.end(); ++it) {
				rows_ = std::max(it->first.first + 1, rows_);
				cols_ = std::max(it->first.second + 1, cols_);
			}

			assert(rows_ > 0 || data_.empty());
			assert(cols_ > 0 || data_.empty());

			Integer structure[2] = { rows_, cols_ };
			comm_.all_reduce(&structure, 2, MPIMax());

			rows_ = structure[0];
			cols_ = structure[1];
		}

		//synched
		bool is_diagonal() const
		{
			int ret = 1;
			for(ConstMapIter it = data_.begin(); it != data_.end(); ++it) {
				if(it->first.first != it->first.second) {
					ret = 0;
					break;
				}
			}

			comm_.all_reduce(&ret, 1, MPIMin());
			return ret;
		}

		inline bool is_zero() const { return (rows_ == 0) | (cols_ == 0); }

		SparseMatrix(const Communicator &comm,
			const Integer rows, 
			const Integer cols, 
			const Integer local_rows, 
			const Integer local_cols)
		: comm_(comm), 
		data_(), 
		rows_(rows), 
		cols_(cols), 
		local_rows_(local_rows), 
		local_cols_(local_cols)
		{}

		inline Real &add(const Integer i, const Integer j, const Real value)
		{
			return at(i, j) += value;
		}

		inline Real & push_entry(const Integer i, const Integer j, const Real &entry)
		{
			return (at(i, j) = entry);
		}

		inline void set(const Integer i, const Integer j, const Real &entry)
		{
			push_entry(i, j, entry);
		}

		inline Real operator()(const Integer i, const Integer j) const
		{
			return at(i, j);
		}

		inline Real at(const Integer i, const Integer j) const {
			assert(i < rows() || rows() == 0);
			assert(j < cols() || cols() == 0);
			assert(i >= 0);
			assert(j >= 0);

			ConstMapIter it = data_.find(IntPair(i, j));
			if(it == data_.end()) {
				return 0;
			}
			return it->second;
		}

		inline void remove_zeros(const Real tol)
		{
			for(MapIter it = data_.begin(); it != data_.end(); ) {
				if(std::abs(it->second) < tol) {
					data_.erase(it++);
					continue;
				}
				++it;
			}
		}

		///@brief values in range begin end needs to be sorted in ascending order
		template<class Iterator>
		inline void remove_rows(const Iterator &begin, const Iterator &end)
		{
			if(begin == end) return;

			assert(std::is_sorted(begin, end));

			Iterator remit_ = begin;
			for(MapIter it = data_.begin(); it != data_.end() && remit_ != end; ) {
				const Integer r = it->first.first;
				const Integer row = *rem_it;

				if(row > r)  {
					++it;
					continue;
				}

				if(row < r) {
					++rem_it;
					continue;
				}

				data_.erase(it++);
			}
		}

		inline Real & at(const Integer i, const Integer j)  {
			assert(i < rows() || rows() == 0);
			assert(j < cols() || cols() == 0);
			assert(i >= 0);
			assert(j >= 0);

			return data_[IntPair(i, j)];
		}

		inline void set_identity()
		{
			Integer n = std::min(rows(), cols());
			clear();
			for(Integer i = 0; i < n; ++i) {
				push_entry(i, i, 1);
			}
		}

		inline void set_identity_at(const std::vector<bool> &row_selector)
		{
			for(MapIter it = data_.begin(); it != data_.end(); ) {
				const Integer row = it->first.first;
				if(row_selector[row]) {
					const Integer col = it->first.second;
					if(row == col) {
						it->second = 1;
					} else {
						// it->second = 0;
						data_.erase(it++);
						continue;
					}
				}

				++it;
			}
		}

		inline void set_zero_rows_at(const std::vector<bool> &row_selector)
		{
			for(MapIter it = data_.begin(); it != data_.end(); ) {
				const Integer row = it->first.first;
				if(row_selector[row]) {
					data_.erase(it++);
					continue;
				}
				++it;
			}
		}

		template<class SparseMatrix>
		SparseMatrix &operator += (const SparseMatrix &expr)
		{
			for(auto it = expr.iter(); it; ++it) {
				const Real value = *it;
				if(value != 0) {
					add(it.row() , it.col(), value);
				}
			}

			return *this;
		}

		template<class Aggregator>
		SparseMatrix &aggregate(const SparseMatrix &expr, const Aggregator &aggr)
		{
			for(auto it = expr.iter(); it; ++it) {
				const Real value = *it;
				Real &val = at(it.row() , it.col());
				Real temp = val;
				aggr(temp, value);
				if(temp != 0) {
					val = temp;
				}
			}
			return *this;
		}

		SparseMatrix & operator += (const SparseMatrix &expr)
		{
			for(auto it = expr.iter(); it; ++it) {
				const Real value = *it;
				if(value != 0) {
					add(it.row() , it.col(), value);
				}
			}
			return *this;
		}

		inline const Map & data() const {
			return data_;
		}

		inline Map & data()  {
			return data_;
		}

		inline bool empty() const
		{
			return data_.empty();
		}

		void write(OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("SparseMatrix", os);

			os << Integer(data_.size());
			os << rows_;
			os << cols_;

			assert(rows() != 0 || data_.empty());
			assert(cols() != 0 || data_.empty());

			for(ConstMapIter vIt = data_.begin(); vIt != data_.end(); ++vIt) {
				const Integer row = vIt->first.first;
				const Integer col = vIt->first.second;
				os << row << col << vIt->second;
			}

			CHECK_STREAM_WRITE_END("SparseMatrix", os);
		}

		void read(InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("SparseMatrix", is);

			Integer nValues;

			is >> nValues;
			is >> rows_;
			is >> cols_;

			assert(rows() != 0 || nValues == 0);
			assert(cols() != 0 || nValues == 0);

			Integer row, col;
			for(Integer v = 0; v < nValues; ++v) {
				is >> row >> col;
				is >> at(row, col);
			}

			CHECK_STREAM_READ_END("SparseMatrix", is);
		}

		SparseMatrix &operator *=(const Real &scale_factor)
		{
			for(MapIter vIt = data_.begin(); vIt != data_.end(); ++vIt) {
				vIt->second *= scaleFactor;
			}

			return *this;
		}

		template<class Iterator, typename OtherReal>
		void copy_rows(const Iterator &begin, const Iterator &end, SparseMatrix<OtherReal> &result) const
		{
			if(begin == end) return;
			assert(std::is_sorted(begin, end));

			Iterator remit_ = begin;
			for(ConstMapIter it = data_.begin(); it != data_.end() && remit_ != end; ) {
				const Integer r = it->first.first;
				const Integer row = *rem_it;

				if(row > r)  {
					++it;
					continue;
				}

				if(row < r) {
					++rem_it;
					continue;
				}

				result.push_entry(row, it->first.second, it->second);
				++it;
			}
		}

		inline SparseMatrix local_transposed() const { 
			SparseMatrix mat(comm_, rows(), cols(), local_rows(), local_cols());

			for(auto it = iter(); it; ++it) {
				mat.push_entry(it.col(), it.row(), *it);
			}

			return mat;
		}

		virtual const std::string name() const { return "SparseMatrix"; }

		inline SparseMatrix lumped() const
		{
			SparseMatrix ret(rows(), cols());

			for(ConstMapIter it = data_.begin(); it != data_.end(); ++it) {
				ret.add(it->first.first, it->first.first, it->second);
			}

			return ret;
		}

		inline std::vector<Real> sum_cols() const
		{
			std::vector<Real> ret(local_rows(), 0);

			for(ConstMapIter it = data_.begin(); it != data_.end(); ++it) {
				ret[it->first.first] += it->second;
			}

			return ret;
		}

		class ConstIter : public std::iterator<std::forward_iterator_tag, Real> {
		public:
			typedef _Real Real;

		private:
			typedef typename SparseMatrix::ConstMapIter Iter;

			const SparseMatrix &expr_;
			Iter it_;

		public:  
			inline ConstIter(const SparseMatrix &expr)
			: expr_(expr), it_(expr.data().begin())
			{}

			inline ConstIter(const ConstIter &other)
			: expr_(other.expr()), it_(other.it())
			{}

			inline ConstIter(const SparseMatrix &expr, const Iter &begin)
			: expr_(expr), it_(begin)
			{}

			inline Integer index() const { 
				using std::distance;
				return distance(expr_.data().begin(), it_); 
			}

			friend Integer distance(const ConstIter &begin, const ConstIter &end)
			{
				using std::distance;
				return distance(begin._it, end._it);
			}

			inline operator bool() const 
			{
				return it_ != expr_.data().end();
			}

			inline const Real & operator *() const{
				return it_->second;
			}

			inline Integer row() const {
				return it_->first.first;
			}

			inline Integer col() const {
				return it_->first.second;
			}

			inline ConstIter next_row() const 
			{
				Iter result = it_;
				while(result != expr_.data().end()) {
					if(result.first.first != it_.first.first) {
						break;
					}

					++result;
				}
				return ConstIter(expr_, result);
			}

			inline void set(const ConstIter &other)
			{
				//must be the same object iter
				assert(&expr_ == &other.expr_); 
				it_ = other.it_;
			}

			inline ConstIter & operator++()  {
				++it_;
				return *this;	
			}

			inline bool operator != (const ConstIter &other) const
			{
				return it_ != other.it_;
			}

			inline bool operator == (const ConstIter &other) const
			{
				return it_ == other.it_;
			}

			inline bool operator < (const ConstIter &other) const
			{
				return it_ < other.it_;
			}
		};

		inline ConstIter iter() const { return ConstIter(*this); }

		Integer local_n_non_zero_rows() const
		{
			ConstIter it = iter();

			if(!it) return 0;

			Integer lastRow  = it.row();
			Integer result = bool(it);

			for(; it; ++it) {
				const Integer row = it.row();
				if(row != lastRow) {
					lastRow = row;
					++result;
				}
			}

			return result;
		}

		//synched
		inline Integer n_non_zero_rows() const
		{
			Integer res = local_n_non_zero_rows();
			comm_.all_reduce(&res, 1, MPISum());
			return res;
		}

		Integer local_max_entries_x_col() const
		{
			ConstIter it = iter();

			if(!it) return 0;

			Integer lastRow  = it.row();
			Integer result = 0;

			Integer current_n_cols = 0;
			for(; it; ++it) {
				const Integer row = it.row();
				if(row != lastRow) {
					lastRow = row;
					result = std::max(current_n_cols, result);
					current_n_cols = 0;
				}

				++current_n_cols;
			}

			return result;
		}

		//synched
		inline Integer max_entries_x_col() const
		{
			Integer res = local_max_entries_x_col();
			comm_.all_reduce(&res, 1, MPIMax());
			return res;
		}

		template< typename AssociativeOperator >
		inline const Real local_reduce(AssociativeOperator op) const {
			return local_reduce(*this, op, 0);
		}

		template< typename AssociativeOperator >
		inline Real local_reduce(AssociativeOperator op, const Real initial_value) const {
			Real result = initial_value;

			for(auto it = iter(); it; ++it) {
				result = op(result, *it);
			}

			return result;
		}

		inline Real local_max() const {
			return local_reduce(std::max<Real>);
		}

		inline Real local_min() const {
			return local_reduce(std::min<Real>);
		}

		inline Real local_abs_max() const {
			return local_reduce([](const Real left, const Real right) -> Real{
				return std::max(std::abs(left), std::abs(right));
			});
		}

		inline Real local_abs_min() const {
			return local_reduce([](const Real left, const Real right) -> Real{
				return std::min(std::abs(left), std::abs(right));
			});
		}

		inline Real local_abs_sum() const {
			return local_reduce([](const Real left, const Real right) -> Real {
				return left + std::abs(right);
			});
		}

		inline Real local_sum() const {
			return local_reduce(std::plus<Real>());
		}

		//synched
		inline Real sum() const
		{
			Real res = local_sum();
			comm.all_reduce(&res, 1, MPISum());
			return res;
		}
	};
} /* express */
#endif // MOONOLITH_MAP_SPARSE_MATRIX_HPP
