#include "TestUtils.hpp"
#include "../CPU/TrackAnalysisAdapter.hpp"

#include "tracking/TrackAnalysis.hpp"
#include "tracking/Tracks.hpp"

#include <array>
#include <span>
#include <tuple>

namespace palm_tracer::cpu {
namespace {
constexpr double GUARD = -12345.0; ///< Valeur protégeant les bornes des sorties.

/// <summary>Décode les lignes irrégulières dans les limites du tampon fourni.</summary>
Table Decode(const std::span<const double> buffer)
{
	Table result;
	size_t offset = 0;
	while (offset < buffer.size() && buffer[offset] >= 0) {
		const auto Length = static_cast<size_t>(buffer[offset++]);
		if (Length > buffer.size() - offset) {
			ADD_FAILURE() << "Variable-length row exceeds the buffer";
			return {};
		}
		result.emplace_back(buffer.begin() + static_cast<ptrdiff_t>(offset), buffer.begin() + static_cast<ptrdiff_t>(offset + Length));
		offset += Length;
	}
	EXPECT_LT(offset, buffer.size());
	if (offset < buffer.size()) { EXPECT_DOUBLE_EQ(buffer[offset], -1.0); }
	return result;
}

/// <summary>Compare le tableau commun avec et sans résultat du linéaire initial.</summary>
class CombinedFitRowsTests : public testing::TestWithParam<std::tuple<size_t, size_t>> { };
} // namespace

/// <summary>Écrit les quatre tableaux et conserve les cases des plans manquants.</summary>
TEST(TrackAnalysisAdapterTests, WritesFourOutputsWithPlaneWindows)
{
	constexpr std::array Input{
		1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0,
		1.0, 2.0, 2.0, 1.0, 0.0, 0.0, 1.0, 1.0,
		1.0, 3.0, 3.0, 2.0, 0.0, 0.0, 1.0, 1.0,
		1.0, 6.0, 4.0, 5.0, 0.0, 0.0, 1.0, 1.0,
	};
	std::array<double, 10> msd{};
	std::array<double, 8> instant{}, speed{};
	std::array<double, 22> fits{};
	msd.fill(GUARD);
	instant.fill(GUARD);
	speed.fill(GUARD);
	fits.fill(GUARD);
	ASSERT_TRUE(AnalyzeTracks(Input.data(), msd.data() + 1, instant.data() + 1, speed.data() + 1, fits.data() + 1, 4,
		false, 1, 1, 3, 5));
	ExpectTableNear(Decode(std::span(msd).subspan(1, 8)), {{1, 1, 4, 9, 16, 25}}, 1e-12);
	ExpectTableNear(Decode(std::span(instant).subspan(1, 6)), {{1, 0.75, -1, -1}}, 1e-5);
	ExpectTableNear(Decode(std::span(speed).subspan(1, 6)), {{1, -1, -1, 1}}, 1e-12);
	const auto Fits = Decode(std::span(fits).subspan(1, 20));
	ASSERT_EQ(Fits.size(), 1);
	// La coupure retire tous les écarts des fits globaux. Le fit initial et ses métadonnées restent disponibles.
	ASSERT_EQ(Fits.front().size(), 18);
	EXPECT_EQ(Fits.front()[0], 1);
	EXPECT_EQ(Fits.front()[1], 6);
	EXPECT_NEAR(Fits.front()[3], 1, 1e-5);
	EXPECT_EQ(std::vector<double>(Fits.front().begin() + 6, Fits.front().end()), std::vector<double>(12, -1));
	for (const auto& Buffer : {std::span<double>(msd), std::span<double>(instant), std::span<double>(speed), std::span<double>(fits)}) {
		EXPECT_DOUBLE_EQ(Buffer.front(), GUARD);
		EXPECT_DOUBLE_EQ(Buffer.back(), GUARD);
	}
}

/// <summary>Vérifie l’ordre des quatre blocs, en gardant les lignes avec des fits partiellement ou totalement absents.</summary>
TEST_P(CombinedFitRowsTests, WritesCombinedFitRows)
{
	auto input = LoadCsv(InputPath / "tracking2.csv");
	for (auto& row : input) { row[5] = 0; }
	input.push_back({7, 8, 7, 0, 0, 0, 12, 1});
	const auto Values                     = Flatten(input, {0, 1, 2, 3, 4, 5, 6, 7});
	const auto [FitLength, LastToExclude] = GetParam();

	constexpr size_t ColumnCount = 18;
	constexpr size_t Capacity    = (2 * (1 + ColumnCount)) + 1;
	std::array<double, Capacity + 2> output{};
	output.fill(GUARD);
	std::array<double, 8> msd{};
	std::array<double, 5> instant{}, speed{};
	ASSERT_TRUE(AnalyzeTracks(Values.data(), msd.data(), instant.data(), speed.data(), output.data() + 1, input.size(),
		false, 1.0, 1.0, FitLength, LastToExclude));

	// Les calculs de TrackAnalysis servent de référence pour vérifier uniquement la sérialisation.
	tracking::Tracks tracks;
	tracks.LoadTracks(Values.data(), input.size(), 1);
	ASSERT_EQ(tracks.GetTracks().size(), 2);
	const auto Reference = tracking::analysis::TrackAnalysis(FitLength, false, 1, LastToExclude).Compute(tracks.GetTracks().front());
	ASSERT_EQ(Reference.fits.initial.has_value(), FitLength == 4);
	ASSERT_TRUE(Reference.fits.linear.has_value());
	ASSERT_TRUE(Reference.fits.power.has_value());
	ASSERT_FALSE(Reference.fits.exponential.has_value());
	const auto& Fit = Reference.fits;
	std::vector<double> expected{1, 6, 21};
	if (Fit.initial) { expected.insert(expected.end(), Fit.initial->begin(), Fit.initial->end()); }
	else { expected.insert(expected.end(), 3, -1.0); }
	expected.insert(expected.end(), Fit.linear->begin(), Fit.linear->end());
	expected.insert(expected.end(), Fit.power->begin(), Fit.power->end());
	expected.insert(expected.end(), 5, -1.0);

	std::vector<double> shortTrack(ColumnCount, -1.0);
	shortTrack[0]     = 7;
	shortTrack[1]     = 1;
	shortTrack[2]     = 12;
	const auto Actual = Decode(std::span(output).subspan(1, Capacity));
	ASSERT_EQ(Actual.size(), 2);
	EXPECT_EQ(Actual[0], expected);
	EXPECT_EQ(Actual[1], shortTrack);
	EXPECT_DOUBLE_EQ(output.front(), GUARD);
	EXPECT_DOUBLE_EQ(output.back(), GUARD);
}

INSTANTIATE_TEST_SUITE_P(, CombinedFitRowsTests,
                           testing::Values(std::tuple{size_t{4}, size_t{0}}, std::tuple{size_t{6}, size_t{0}}, std::tuple{size_t{4}, size_t{2}}),
                           ([](const testing::TestParamInfo<std::tuple<size_t, size_t>>& info) {
	                           constexpr std::array Names{"WithInitial", "WithoutInitial", "WithExclusion"};
	                           return Names[info.index];
	                           }));

/// <summary>Une entrée vide écrit uniquement les sentinelles des quatre sorties.</summary>
TEST(TrackAnalysisAdapterTests, WritesEmptySentinels)
{
	std::array msd{GUARD, GUARD, GUARD};
	std::array instant{GUARD, GUARD, GUARD};
	std::array fit{GUARD, GUARD, GUARD};
	std::array speed{GUARD, GUARD, GUARD};
	ASSERT_TRUE(AnalyzeTracks(nullptr, msd.data() + 1, instant.data() + 1, speed.data() + 1, fit.data() + 1, 0,
		true, 1.0, 1.0, 4, 0));
	for (const auto& Output : {msd, instant, fit, speed}) {
		EXPECT_DOUBLE_EQ(Output.front(), GUARD);
		EXPECT_DOUBLE_EQ(Output[1], -1.0);
		EXPECT_DOUBLE_EQ(Output.back(), GUARD);
	}
}
} // namespace palm_tracer::cpu
