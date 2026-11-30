#pragma once

/* *Sigh* - oh boy.
 * This was CBT legit, but in a pleasurable way (do not report me to HR please, otherwise I starve).
 * The two tuple traits matter cause fmt probes the tuple formattability first.
 * For MatrixXd, that probe can hit Eigen’s assertion (lol)
 * that structured bindings require fixed dimensions.
 * The range trait then clears the remaining overlap for matrix types.
 * */

#include "Eigen.h"
#include "monad/accessories/formatting.hxx"
#include "monad/fmt/ostream.h"

template<typename Scalar,
	int RowsAtCompileTime,
	int ColsAtCompileTime,
	int Options,
	int MaxRowsAtCompileTime,
	int MaxColsAtCompileTime
> struct fmt::is_tuple_like<
	Eigen::Matrix<
		Scalar,
		RowsAtCompileTime,
		ColsAtCompileTime,
		Options,
		MaxRowsAtCompileTime,
		MaxColsAtCompileTime
	>
> : std::false_type {};

template<typename Scalar,
	int RowsAtCompileTime,
	int ColsAtCompileTime,
	int Options,
	int MaxRowsAtCompileTime,
	int MaxColsAtCompileTime
> struct fmt::is_tuple_formattable<
	Eigen::Matrix<
		Scalar,
		RowsAtCompileTime,
		ColsAtCompileTime,
		Options,
		MaxRowsAtCompileTime,
		MaxColsAtCompileTime
	>, char
> : std::false_type {};

template<typename Scalar,
	int RowsAtCompileTime,
	int ColsAtCompileTime,
	int Options,
	int MaxRowsAtCompileTime,
	int MaxColsAtCompileTime
> struct fmt::range_format_kind<
	Eigen::Matrix<
		Scalar,
		RowsAtCompileTime,
		ColsAtCompileTime,
		Options,
		MaxRowsAtCompileTime,
		MaxColsAtCompileTime
	>, char,
	typename std::enable_if_t<(RowsAtCompileTime != 1 && ColsAtCompileTime != 1)>
> : std::integral_constant<fmt::range_format, fmt::range_format::disabled> {};

template<typename Scalar,
	int RowsAtCompileTime,
	int ColsAtCompileTime,
	int Options,
	int MaxRowsAtCompileTime,
	int MaxColsAtCompileTime
> struct fmt::formatter<
	Eigen::Matrix<
		Scalar,
		RowsAtCompileTime,
		ColsAtCompileTime,
		Options,
		MaxRowsAtCompileTime,
		MaxColsAtCompileTime
	>, char,
	typename std::enable_if_t<(RowsAtCompileTime != 1 && ColsAtCompileTime != 1)>
> : fmt::ostream_formatter {};
