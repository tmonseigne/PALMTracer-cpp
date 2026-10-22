///-------------------------------------------------------------------------------------------------
///
/// \file Structs.hpp
/// <summary>Fichier de structures nécessaire aux algorithmes.
/// </summary>
/// \author Thibaut Monseigne (CNRS).
/// \version 1.3.0.
/// \date 01/07/2025.
/// \copyright <a href="https://choosealicense.com/licenses/agpl-3.0/">GNU Affero General Public License v3.0</a>.
///
///-------------------------------------------------------------------------------------------------

#pragma once
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <iostream>
#include <stdexcept>

namespace palm_tracer {
/// <summary>Coordonnées 2D du type indiqué, associées à une valeur scalaire flottante.</summary>
/// <typeparam name="T">Type des coordonnées.</typeparam>
template <typename T>
struct Point2 {
	T x,      ///< Coordonnée horizontale (axe X).
	  y;      ///< Coordonnée verticale (axe Y).
	double v; ///< Valeur associée au point (intensité, poids, erreur, etc.).

	/// <summary>Trie les pixels par valeur décroissante.</summary>
	bool operator<(const Point2& other) const requires std::same_as<T, size_t> { return v > other.v; }
};

/// <summary>Coordonnées 3D du type indiqué, associées à une valeur scalaire flottante.</summary>
/// <typeparam name="T">Type des coordonnées.</typeparam>
template <typename T>
struct Point3 {
	T x,      ///< Coordonnée horizontale (axe X).
	  y,      ///< Coordonnée verticale (axe Y).
	  z;      ///< Coordonnée de profondeur (axe Z).
	double v; ///< Valeur associée au point (intensité, poids, erreur, etc.).
};

using Pixel   = Point2<size_t>; ///< Pixel à coordonnées entières et valeur flottante.
using Point2D = Point2<double>; ///< Point 2D à coordonnées et valeur flottantes.
using Voxel   = Point3<size_t>; ///< Voxel à coordonnées entières et valeur flottante.
using Point3D = Point3<double>; ///< Point 3D à coordonnées et valeur flottantes.

/// <summary>Vecteur de coordonnées (x, y) du type indiqué.</summary>
/// <typeparam name="T">Type des coordonnées.</typeparam>
template <typename T>
struct Vec2 {
	T x, ///< Coordonnée horizontale (axe X).
	  y; ///< Coordonnée verticale (axe Y).

	/// <summary>Additionne les coordonnées de deux vecteurs.</summary>
	Vec2 operator+(const Vec2& other) const { return {.x = x + other.x, .y = y + other.y}; }
	/// <summary>Soustrait les coordonnées de deux vecteurs.</summary>
	Vec2 operator-(const Vec2& other) const { return {.x = x - other.x, .y = y - other.y}; }
	/// <summary>Multiplie les coordonnées de deux vecteurs.</summary>
	Vec2 operator*(const Vec2& other) const { return {.x = x * other.x, .y = y * other.y}; }
	/// <summary>Divise les coordonnées de deux vecteurs.</summary>
	Vec2 operator/(const Vec2& other) const { return {.x = x / other.x, .y = y / other.y}; }

	/// <summary>Ajoute un scalaire à chaque coordonnée.</summary>
	Vec2 operator+(const T scalar) const { return {.x = x + scalar, .y = y + scalar}; }
	/// <summary>Soustrait un scalaire à chaque coordonnée.</summary>
	Vec2 operator-(const T scalar) const { return {.x = x - scalar, .y = y - scalar}; }
	/// <summary>Multiplie chaque coordonnée par un scalaire.</summary>
	Vec2 operator*(const T scalar) const { return {.x = x * scalar, .y = y * scalar}; }
	/// <summary>Divise chaque coordonnée par un scalaire.</summary>
	Vec2 operator/(const T scalar) const { return {.x = x / scalar, .y = y / scalar}; }

	/// <summary>Calcule le nombre de pixels défini par les dimensions entières.</summary>
	[[nodiscard]] size_t GetSize() const requires std::same_as<T, size_t> { return x * y; }
	/// <summary>Borne les coordonnées entières entre zéro et les limites incluses.</summary>
	[[nodiscard]] Vec2 Clamp(const Vec2& other) const requires std::same_as<T, size_t>
	{
		return {.x = std::clamp<T>(x, 0, other.x), .y = std::clamp<T>(y, 0, other.y)};
	}
};

/// <summary>Vecteur de coordonnées (x, y, z) du type indiqué.</summary>
/// <typeparam name="T">Type des coordonnées.</typeparam>
template <typename T>
struct Vec3 {
	T x, ///< Coordonnée horizontale (axe X).
	  y, ///< Coordonnée verticale (axe Y).
	  z; ///< Coordonnée de profondeur (axe Z).

	/// <summary>Calcule le nombre de pixels d'un plan défini par les dimensions entières.</summary>
	[[nodiscard]] size_t GetPlaneSize() const requires std::same_as<T, size_t> { return x * y; }
	/// <summary>Calcule le nombre de voxels défini par les dimensions entières.</summary>
	[[nodiscard]] size_t GetSize() const requires std::same_as<T, size_t> { return x * y * z; }
	/// <summary>Convertit les coordonnées entières en indice linéaire dans le volume indiqué.</summary>
	[[nodiscard]] size_t GetIndex(const Vec3& size) const requires std::same_as<T, size_t> { return (((z * size.y) + y) * size.x) + x; }
	/// <summary>Calcule les coordonnées entières à mi-dimension, arrondies vers le bas.</summary>
	[[nodiscard]] Vec3 GetMid() const requires std::same_as<T, size_t> { return {.x = x / 2, .y = y / 2, .z = z / 2}; }

	/// <summary>Borne les coordonnées entières entre zéro et les limites incluses.</summary>
	[[nodiscard]] Vec3 Clamp(const Vec3& other) const requires std::same_as<T, size_t>
	{
		return {.x = std::clamp<T>(x, 0, other.x), .y = std::clamp<T>(y, 0, other.y), .z = std::clamp<T>(z, 0, other.z)};
	}

	/// <summary>Additionne les coordonnées de deux vecteurs.</summary>
	Vec3 operator+(const Vec3& other) const { return {.x = x + other.x, .y = y + other.y, .z = z + other.z}; }
	/// <summary>Soustrait les coordonnées de deux vecteurs.</summary>
	Vec3 operator-(const Vec3& other) const { return {.x = x - other.x, .y = y - other.y, .z = z - other.z}; }
	/// <summary>Multiplie les coordonnées de deux vecteurs.</summary>
	Vec3 operator*(const Vec3& other) const { return {.x = x * other.x, .y = y * other.y, .z = z * other.z}; }
	/// <summary>Divise les coordonnées de deux vecteurs.</summary>
	Vec3 operator/(const Vec3& other) const { return {.x = x / other.x, .y = y / other.y, .z = z / other.z}; }

	/// <summary>Ajoute un scalaire à chaque coordonnée.</summary>
	Vec3 operator+(const T scalar) const { return {.x = x + scalar, .y = y + scalar, .z = z + scalar}; }
	/// <summary>Soustrait un scalaire à chaque coordonnée.</summary>
	Vec3 operator-(const T scalar) const { return {.x = x - scalar, .y = y - scalar, .z = z - scalar}; }
	/// <summary>Multiplie chaque coordonnée par un scalaire.</summary>
	Vec3 operator*(const T scalar) const { return {.x = x * scalar, .y = y * scalar, .z = z * scalar}; }
	/// <summary>Divise chaque coordonnée par un scalaire.</summary>
	Vec3 operator/(const T scalar) const { return {.x = x / scalar, .y = y / scalar, .z = z / scalar}; }

	/// <summary>Accède en lecture à une coordonnée par indice (0 → x, 1 → y, 2 → z).</summary>
	T operator[](const size_t index) const
	{
		switch (index) {
			case 0: return x;
			case 1: return y;
			case 2: return z;
			default: throw std::out_of_range("Vec3D index must be 0, 1 or 2.");
		}
	}

	/// <summary>Accède en écriture à une coordonnée par indice (0 → x, 1 → y, 2 → z).</summary>
	T& operator[](const size_t index)
	{
		switch (index) {
			case 0: return x;
			case 1: return y;
			case 2: return z;
			default: throw std::out_of_range("Vec3D index must be 0, 1 or 2.");
		}
	}

	/// <summary>Calcule la norme euclidienne du vecteur flottant.</summary>
	[[nodiscard]] double Norm() const requires std::same_as<T, double> { return std::sqrt((x * x) + (y * y) + (z * z)); }
};

using Vec2I = Vec2<size_t>; ///< Coordonnées 2D entières.
using Vec2D = Vec2<double>; ///< Coordonnées 2D flottantes.
using Vec3I = Vec3<size_t>; ///< Coordonnées 3D entières.
using Vec3D = Vec3<double>; ///< Coordonnées 3D flottantes.


//-------------------------------------------------------------------------------------------------
//------------------------------------------ Conversions ------------------------------------------
//-------------------------------------------------------------------------------------------------
/// <summary>Récupère les coordonnées depuis un index et les dimensions du volume.</summary>
/// <param name="index">Index dans le volume.</param>
/// <param name="size">Dimensions du volume.</param>
/// <returns> Un vecteur de position</returns>
inline Vec3I GetCoord3D(size_t index, const Vec3I& size)
{
	Vec3I res{.x = index % size.x, .y = 0, .z = 0};
	index /= size.x;
	res.y = index % size.y;
	index /= size.y;
	res.z = index;
	return res;
}

/// <summary>Cast des Coordonnées (entières) vers les Coordonnées (flottantes).</summary>
/// <param name="c">Coordonnées entières.</param>
/// <returns> Coordonnées flottantes.</returns>
inline Vec3D CoordToVec(const Vec3I& c) { return Vec3D{.x = static_cast<double>(c.x), .y = static_cast<double>(c.y), .z = static_cast<double>(c.z)}; }

/// <summary>Cast des Coordonnées (entières) vers les Coordonnées (flottantes).</summary>
/// <param name="c">Coordonnées entières.</param>
/// <returns> Coordonnées flottantes.</returns>
inline Vec2D CoordToVec(const Vec2I& c) { return Vec2D{.x = static_cast<double>(c.x), .y = static_cast<double>(c.y)}; }

//-------------------------------------------------------------------------------------------------
//------------------------------------------- Surcharges ------------------------------------------
//-------------------------------------------------------------------------------------------------

/// <summary>Affiche les coordonnées d'un vecteur 2D au format (x, y).</summary>
template <typename T>
inline std::ostream& operator<<(std::ostream& os, const Vec2<T>& c)
{
	os << "(" << c.x << ", " << c.y << ")";
	return os;
}

/// <summary>Affiche les coordonnées d'un vecteur 3D au format (x, y, z).</summary>
template <typename T>
inline std::ostream& operator<<(std::ostream& os, const Vec3<T>& c)
{
	os << "(" << c.x << ", " << c.y << ", " << c.z << ")";
	return os;
}
} // namespace palm_tracer
