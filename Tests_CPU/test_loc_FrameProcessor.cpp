#include "TestUtils.hpp"
#include "TiffManagement.hpp"
#include "localization/FrameProcessor.hpp"

#include <algorithm>
#include <array>
#include <compare>
#include <limits>

namespace palm_tracer::localization {
namespace {
constexpr std::array Params{7.0, 1.0, 2.0, 0.0}; ///< Paramètres communs des ajustements.

/// <summary>Réutilisation du processeur sans ajustement et avec ajustement complet.</summary>
class FrameProcessorTests : public testing::TestWithParam<size_t> { };

/// <summary>Capacités indépendantes du tampon de localisations d'une image.</summary>
class FrameCapacityTests : public testing::TestWithParam<size_t> { };

/// <summary>Compare toutes les colonnes de résultats obtenus après réutilisation.</summary>
void ExpectLocalizationsEqual(const FrameLocalizations& actual, const FrameLocalizations& expected)
{
	ASSERT_EQ(actual.size(), expected.size());
	for (size_t row = 0; row < expected.size(); ++row) {
		SCOPED_TRACE("Localisation " + std::to_string(row));
		for (size_t column = 0; column < localization_columns::Count; ++column) {
			SCOPED_TRACE("Colonne " + std::to_string(column));
			EXPECT_DOUBLE_EQ(actual[row][column], expected[row][column]);
		}
	}
}
} // namespace

/// <summary>Réutilise le même processeur et le même résultat après changements d'image et de seuil.</summary>
TEST_P(FrameProcessorTests, ReusesWorkspaceAcrossImagesAndThresholds)
{
	const size_t Fit = GetParam();
	std::vector<uint16_t> pixels;
	Vec3I dim{};
	LoadTiff3D((InputPath / "stack.tif").string().c_str(), pixels, dim);
	ASSERT_GE(dim.z, 2);
	const Vec2I Dim{.x = dim.x, .y = dim.y};
	const auto Size = dim.GetPlaneSize();
	const std::vector<uint16_t> Black(Size, 0);
	const size_t Capacity = Size;
	FrameProcessor processor(Dim, Capacity, 0.0, Fit, Params.data());
	FrameLocalizations points;
	processor.Process(pixels.data(), 103.6, points);
	ASSERT_FALSE(points.empty());
	const auto First = points;

	processor.Process(Black.data(), 103.6, points);
	EXPECT_TRUE(points.empty());

	processor.Process(pixels.data() + Size, 103.6, points);
	FrameProcessor fresh(Dim, Capacity, 0.0, Fit, Params.data());
	FrameLocalizations expected;
	fresh.Process(pixels.data() + Size, 103.6, expected);
	ASSERT_FALSE(expected.empty());
	ExpectLocalizationsEqual(points, expected);

	processor.Process(pixels.data(), std::numeric_limits<double>::max(), points);
	EXPECT_TRUE(points.empty());
	processor.Process(pixels.data(), 103.6, points);
	ExpectLocalizationsEqual(points, First);
}

INSTANTIATE_TEST_SUITE_P(, FrameProcessorTests, testing::Values(size_t{0}, size_t{4}),
                           [](const testing::TestParamInfo<size_t>& info) { return info.param == 0 ? "NoFit" : "GaussianTheta"; });

/// <summary>Limite la sortie, remplace les valeurs antérieures et conserve le tri Y/X.</summary>
TEST_P(FrameCapacityTests, LimitsAndSortsOutput)
{
	std::vector<uint16_t> pixels;
	Vec3I dim{};
	LoadTiff3D((InputPath / "stack.tif").string().c_str(), pixels, dim);
	const size_t Capacity = GetParam();
	FrameProcessor processor({.x = dim.x, .y = dim.y}, Capacity, 0.0, 0, Params.data());
	FrameLocalizations points(Capacity + 1);
	processor.Process(pixels.data(), 103.6, points);
	ASSERT_EQ(points.size(), Capacity);
	EXPECT_TRUE(std::ranges::is_sorted(points, [](const auto& a, const auto& b) {
		if (const auto Order = std::weak_order(a[localization_columns::Y], b[localization_columns::Y]); Order != 0) { return Order < 0; }
		return std::weak_order(a[localization_columns::X], b[localization_columns::X]) < 0;
		}));
}

INSTANTIATE_TEST_SUITE_P(, FrameCapacityTests, testing::Values(size_t{0}, size_t{1}, size_t{4}),
                           [](const testing::TestParamInfo<size_t>& info) { return "Capacity" + std::to_string(info.param); });
} // namespace palm_tracer::localization
