#include <cheesemap/kernels/Sphere.hpp>
#include <cheesemap/maps/Dense.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

namespace
{
	template<typename Real>
	using Point = std::array<Real, 3>;

	constexpr double RADIUS = 0.3;

	template<typename Real>
	struct Fixture
	{
		std::mt19937             rng{ 42 };
		std::vector<Point<Real>> points;

		auto random_point(const double extent = 1.0)
		{
			std::uniform_real_distribution<double> dist(-extent, extent);
			return Point<Real>{ Real(dist(rng)), Real(dist(rng)), Real(dist(rng)) };
		}

		void fill(const std::size_t n, const double extent = 1.0)
		{
			while (points.size() < n)
			{
				points.push_back(random_point(extent));
			}
		}

		void move(const double step)
		{
			for (auto & p : points)
			{
				const auto d = random_point(step);
				for (std::size_t i = 0; i < 3; ++i)
				{
					p[i] += d[i];
				}
			}
		}

		// Compares query() and for_each_cell_in_box() with brute force for all points and some other positions
		void check(const chs::Dense<Point<Real>> & map)
		{
			std::size_t n_in_cells = 0;
			for (const auto & cell : map.cells())
			{
				n_in_cells += cell.size();
			}
			ASSERT_EQ(n_in_cells, points.size());

			auto centers = points;
			for (int i = 0; i < 20; ++i)
			{
				centers.push_back(random_point(3.0));
			}
			for (const auto & c : centers)
			{
				const chs::kernels::Sphere<Point<Real>> kernel(c, RADIUS);

				std::vector<std::ptrdiff_t> expected;
				for (const auto & p : points)
				{
					if (kernel.is_inside(p)) { expected.push_back(&p - points.data()); }
				}
				std::vector<std::ptrdiff_t> queried;
				for (const auto * p : map.query(kernel))
				{
					queried.push_back(p - points.data());
				}
				std::vector<std::ptrdiff_t> visited;
				map.for_each_cell_in_box(kernel.box(), [&](const auto & cell) {
					EXPECT_FALSE(cell.empty());
					for (const auto * p : cell)
					{
						if (kernel.is_inside(*p)) { visited.push_back(p - points.data()); }
					}
				});

				ASSERT_EQ(queried, visited);
				std::sort(queried.begin(), queried.end());
				ASSERT_EQ(queried, expected);
			}
		}

		// Compares knn() with brute force
		void check_knn(const chs::Dense<Point<Real>> & map)
		{
			constexpr std::size_t k = 10;
			for (int i = 0; i < 20; ++i)
			{
				const auto          c = random_point(3.0);
				std::vector<double> expected;
				for (const auto & p : points)
				{
					expected.push_back(std::sqrt(chs::sq_distance(c, p)));
				}
				std::sort(expected.begin(), expected.end());
				expected.resize(std::min(k, expected.size()));

				std::vector<double> found;
				for (const auto & [distance, p] : map.knn(k, c))
				{
					found.push_back(distance);
				}
				ASSERT_EQ(found, expected);
			}
		}
	};

	template<typename Real>
	class DenseUpdate : public ::testing::Test, public Fixture<Real>
	{};

	using Reals = ::testing::Types<float, double>;
	TYPED_TEST_SUITE(DenseUpdate, Reals);
} // namespace

TYPED_TEST(DenseUpdate, small_moves)
{
	this->fill(300);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);
	for (int i = 0; i < 30; ++i)
	{
		this->move(0.05);
		map.update(this->points);
		this->check(map);
		this->check_knn(map);
	}
}

TYPED_TEST(DenseUpdate, large_moves_grow_the_box)
{
	this->fill(300);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);
	bool                         rebuilt = false;
	for (int i = 0; i < 15; ++i)
	{
		this->move(0.8);
		rebuilt |= map.update(this->points);
		this->check(map);
		this->check_knn(map);
	}
	EXPECT_TRUE(rebuilt);
}

TYPED_TEST(DenseUpdate, resize_with_and_without_reallocation)
{
	this->points.reserve(500);
	this->fill(200);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);

	this->fill(400, 0.8); // append inside the box, before the first update
	EXPECT_FALSE(map.update(this->points));
	this->check(map);

	this->points.resize(50);
	this->move(0.02);
	map.update(this->points);
	this->check(map);

	this->fill(5000); // reallocates
	EXPECT_TRUE(map.update(this->points));
	this->points.resize(300);
	map.update(this->points);
	this->check(map);

	this->points.clear();
	map.update(this->points);
	this->check(map);
	this->fill(100);
	map.update(this->points);
	this->check(map);
}

TYPED_TEST(DenseUpdate, shrink_before_first_update)
{
	this->fill(300);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);
	this->points.resize(100);
	map.update(this->points);
	this->check(map);
}

TYPED_TEST(DenseUpdate, far_away_points_do_not_allocate_a_huge_grid)
{
	this->fill(300);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);
	for (std::size_t i = 0; i < 10; ++i)
	{
		this->points[i][0] = TypeParam(1e6) * TypeParam(i + 1);
	}
	EXPECT_FALSE(map.update(this->points));
	this->check(map);
	this->check_knn(map);
}

TYPED_TEST(DenseUpdate, does_not_reorder_the_points)
{
	this->fill(300);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);
	this->fill(5000); // reallocates
	const auto expected = this->points;
	EXPECT_TRUE(map.update(this->points, chs::flags::build::REORDER));
	EXPECT_EQ(this->points, expected);
}

TYPED_TEST(DenseUpdate, parallel_gives_the_same_cells)
{
	this->fill(20000, 4.0);
	auto                         serial_points = this->points;
	chs::Dense<Point<TypeParam>> serial_map(serial_points, RADIUS);
	chs::Dense<Point<TypeParam>> map(this->points, RADIUS);
	for (int i = 0; i < 5; ++i)
	{
		this->move(0.1);
		std::copy(this->points.begin(), this->points.end(), serial_points.begin());
		EXPECT_EQ(map.update(this->points, chs::flags::build::PARALLEL), serial_map.update(serial_points));

		ASSERT_EQ(map.cells().size(), serial_map.cells().size());
		for (std::size_t c = 0; c < map.cells().size(); ++c)
		{
			const auto & cell        = map.cells()[c];
			const auto & serial_cell = serial_map.cells()[c];
			ASSERT_EQ(cell.size(), serial_cell.size());
			for (std::size_t j = 0; j < cell.size(); ++j)
			{
				ASSERT_EQ(cell[j] - this->points.data(), serial_cell[j] - serial_points.data());
			}
		}
	}
}

auto main(int argc, char ** argv) -> int
{
	::testing::InitGoogleTest(&argc, argv);
	return RUN_ALL_TESTS();
}
