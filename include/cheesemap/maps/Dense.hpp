#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "cheesemap/maps/CMap.hpp"

#include "cheesemap/utils/inline.hpp"

namespace chs
{
	template<typename Point_type, std::size_t Dim = 3>
	class Dense : public CMap<Point_type, Dim, Dense<Point_type, Dim>>
	{
		using Super = CMap<Point_type, Dim, Dense>;
		// grant CMap access
		friend class CMap<Point_type, Dim, Dense>;

		using resolution_type = typename Super::resolution_type;
		using dimensions_type = typename Super::dimensions_type;
		using gbl_idx_type    = typename Super::gbl_idx_type;
		using indices_type    = typename Super::indices_type;
		using cell_type       = typename Super::cell_type;
		using box_type        = typename Super::box_type;

		// update() rebuilds the grid if more than this fraction of the points left the box
		static constexpr double         MAX_OUTSIDE_FRACTION = 0.01;
		// Margin on each side of the new box, relative to its size (at least two cells). Without it,
		// points that keep moving would cause a rebuild in every step
		static constexpr double         BOX_MARGIN           = 0.1;
		// update() does not enlarge the box if the grid would exceed both limits. Otherwise, a few points
		// that move far away would allocate a huge grid
		static constexpr double         CELL_LIMIT_PER_POINT = 64;
		static constexpr double         MIN_CELL_LIMIT       = 1 << 20;
		// update() uses a single thread for fewer points than this
		static constexpr std::ptrdiff_t MIN_POINTS_PARALLEL  = 10'000;

		// Cells of the map
		std::vector<cell_type> cells_;

		// Storage and number of the points in the cells
		const Point_type * data_     = nullptr;
		std::size_t        n_points_ = 0;

		// Cell of each point. Only used by update(), so maps that are never updated do not pay for it.
		std::vector<gbl_idx_type> point_cell_;
		std::vector<gbl_idx_type> new_cell_;

		// Derives the cell of each point from the cells, since the points may have moved already
		void track_points()
		{
			point_cell_.resize(n_points_);
			for (gbl_idx_type c = 0; c < cells_.size(); ++c)
			{
				for (const auto * const p : cells_[c])
				{
					point_cell_[static_cast<std::size_t>(p - data_)] = c;
				}
			}
		}

		void remove_from_cell(const gbl_idx_type c, const Point_type * const p)
		{
			auto & cell = cells_[c];
			// The order within a cell is irrelevant: swap with the last one
			std::swap(*std::find(cell.begin(), cell.end(), p), cell.back());
			cell.pop_back();
		}

		// Fits the box to the points and adds a margin. Keeps the old box and returns false if the grid
		// would be too large
		auto fit_box(const std::vector<Point_type> & points) -> bool
		{
			const auto tight = box_type::mbb(points);
			auto       lo    = tight.min();
			auto       hi    = tight.max();

			double     cells       = 1;
			const auto add_margins = [&]<std::size_t... Is>(std::index_sequence<Is...>) {
				const auto add_margin = [&](const std::size_t i, const double res) {
					const double extent = static_cast<double>(hi[i]) - static_cast<double>(lo[i]);
					const double margin = std::max(2 * res, BOX_MARGIN * extent);
					lo[i] -= margin;
					hi[i] += margin;
					cells *= (extent + 2 * margin) / res + 1;
				};
				(add_margin(Is, std::get<Is>(this->resolutions_)), ...);
			};
			add_margins(std::make_index_sequence<Dim>{});

			const double n = static_cast<double>(points.size());
			if (cells > std::max(MIN_CELL_LIMIT, CELL_LIMIT_PER_POINT * n)) { return false; }

			this->box_ = box_type(std::make_pair(lo, hi));
			return true;
		}

		void rebuild(std::vector<Point_type> & points, const chs::flags::build::flags_t flags)
		{
			for (auto & cell : cells_)
			{
				cell.clear();
			}
			data_     = points.data();
			n_points_ = points.size();
			// Points must keep their index, so they are never reordered here
			if (not points.empty())
			{
				this->init(points, this->resolutions_,
				           flags & ~static_cast<std::size_t>(chs::flags::build::REORDER));
			}
			track_points();
		}

		[[nodiscard]] CHSINLINE auto cell_exists_impl([[maybe_unused]] const indices_type & indices) const
		        -> bool
		{ return true; }

		[[nodiscard]] CHSINLINE auto at_impl(const indices_type & indices) -> cell_type *
		{ return &cells_[this->indices2global(indices)]; }

		[[nodiscard]] CHSINLINE auto at_impl(const indices_type & indices) const -> const cell_type *
		{ return &cells_[this->indices2global(indices)]; }

		CHSINLINE void add_point_impl(const indices_type & idx, Point_type * point_ptr)
		{ cells_[this->indices2global(idx)].emplace_back(point_ptr); }

		void allocate_cells_impl()
		{
			const auto num_cells = [&]<std::size_t... Is>(std::index_sequence<Is...>) {
				std::size_t acc = 1;
				((acc *= std::get<Is>(Super::sizes_)), ...);
				return acc;
			}(std::make_index_sequence<Dim>{});

			cells_.resize(num_cells);
		}

		void shrink_to_fit_impl()
		{
			for (auto & cell : cells_)
			{
				cell.shrink_to_fit();
			}
		}

		public:
		Dense() = delete;

		Dense(std::vector<Point_type> & points, const resolution_type res,
		      chs::flags::build::flags_t flags = {}) :
		        Dense(points, dimensions_type{ n_tuple<Dim>(res) }, flags)
		{}

		Dense(std::vector<Point_type> & points, dimensions_type res, chs::flags::build::flags_t flags = {}) :
		        Super(points, res, flags), data_(points.data()), n_points_(points.size())
		{ this->init(points, res, flags); }

		/** @brief All cells of the grid, including empty ones. A rebuild in update() changes their number. */
		[[nodiscard]] auto cells() const -> const std::vector<cell_type> & { return cells_; }

		/**
		 * @brief Updates the map after points have moved, were appended or were removed from the end.
		 *
		 * Only points that changed their cell are moved. Points outside the box are kept in the closest
		 * border cell, so all queries stay correct. If many points left the box, the grid is rebuilt with
		 * a larger box.
		 *
		 * The map stores pointers to the points. Pass the same vector as in the constructor. If its storage
		 * was reallocated, these pointers are invalid: do not query the map until update() was called, which
		 * then rebuilds the grid.
		 *
		 * @param points The points. They are identified by their index and never reordered.
		 * @param flags With PARALLEL, the cell of each point is computed in parallel. This requires a compiler
		 * with OpenMP enabled, otherwise it runs on one thread. REORDER is ignored.
		 * @return true if the grid was rebuilt.
		 */
		auto update(std::vector<Point_type> & points, const chs::flags::build::flags_t flags = {}) -> bool
		{
			// If the storage was reallocated, the cells hold dangling pointers
			if (data_ != points.data() or points.empty())
			{
				if (not points.empty()) { fit_box(points); }
				rebuild(points, flags);
				return true;
			}
			if (point_cell_.size() != n_points_) { track_points(); }

			// Points removed from the end
			for (std::size_t i = points.size(); i < n_points_; ++i)
			{
				remove_from_cell(point_cell_[i], data_ + i);
			}
			const auto n_old = std::min(points.size(), n_points_);
			const auto n     = static_cast<std::ptrdiff_t>(points.size());
			n_points_        = points.size();
			point_cell_.resize(points.size());
			new_cell_.resize(points.size());

			std::ptrdiff_t              n_outside = 0;
			[[maybe_unused]] const bool parallel =
			        (flags & chs::flags::build::PARALLEL) != 0 and n > MIN_POINTS_PARALLEL;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : n_outside) if (parallel)
#endif
			for (std::ptrdiff_t i = 0; i < n; ++i)
			{
				const auto   idx = static_cast<std::size_t>(i);
				const auto & p   = points[idx];

				new_cell_[idx] = this->indices2global(this->coord2indices(p));
				n_outside += this->box_.is_inside(p) ? 0 : 1;
			}

			if (static_cast<double>(n_outside) > MAX_OUTSIDE_FRACTION * static_cast<double>(n) and
			    fit_box(points))
			{
				rebuild(points, flags);
				return true;
			}

			for (std::size_t i = 0; i < points.size(); ++i)
			{
				const auto c = new_cell_[i];
				if (i < n_old)
				{
					if (c == point_cell_[i]) { continue; }
					remove_from_cell(point_cell_[i], &points[i]);
				}
				cells_[c].push_back(&points[i]);
				point_cell_[i] = c;
			}
			return false;
		}
	};
} // namespace chs