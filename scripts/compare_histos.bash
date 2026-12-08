#!/usr/bin/env bash

script_path=$(readlink -f -- "$0") || exit 1
script_dir=$(dirname -- "$script_path")
source "$script_dir/../exec/common.bash" || exit 1

usage() {
	cat <<EOF
Usage: compare_histos.bash -f FIRST.root SECOND.root -o HISTOGRAM [OPTIONS]
       compare_histos.bash --cat -f FILE.root

  -f, --file     First and second ROOT file, in comparison order.
  -o, --target   Histogram name, including when saved inside a canvas.
  -l, --log      Draw on a log scale. In both mode, applies to the ratio axis.
  -s, --smooth   Smooth with a five-bin triangular window along each axis.
  -m, --mode     ratio (r, 1), diff (d, 2), or both (b, 3) for 1D. Default ratio.
  -c, --cat      List objects in a single ROOT file.
  -h, --help     Show this help.

The shell may expand -f operands before invocation. The comparison is
FIRST / SECOND or FIRST - SECOND, in that order.
EOF
}

cpp_string() {
	printf '%s' "$1" | perl -pe '
		BEGIN { print q{"} }
		s/([\\"])/\\$1/g;
		s/\n/\\n/g;
		s/\r/\\r/g;
		s/\t/\\t/g;
		END { print q{"} }
	'
}

files=()
target=
mode=ratio
log=Log::No
smooth=Smooth::No
list=DoList::No

handle_help() {
	usage
	exit 0
}

handle_target() { target=$1; }
handle_mode() { mode=$1; }
handle_log() { log=Log::Yes; }
handle_smooth() { smooth=Smooth::Yes; }
handle_cat() { list=DoList::Yes; }
handle_files() {
	(( $# )) || die '--file needs at least one path'
	local file
	for file in "$@"; do
		[[ -n $file ]] || die '--file received an empty path'
	done
	files+=("$@")
}

register_opt h help handle_help 0
register_opt o target handle_target 1
register_opt m mode handle_mode 1
register_opt l log handle_log 0
register_opt s smooth handle_smooth 0
register_opt c cat handle_cat 0
register_opt f file handle_files dyn

parse_opts "$@" || exit 2
(( ${#rest_args[@]} == 0 )) || die "unexpected argument(s) '$rest' (see --help)"

case "$mode" in
	ratio|r|1) mode=Mode::Ratio ;;
	diff|d|2) mode=Mode::Difference ;;
	both|b|3) mode=Mode::Both ;;
	*) die "unknown mode '$mode' (expected ratio, diff, or both)" ;;
esac

second=
root_args=(-l --web=off)
if [[ $list == DoList::Yes ]]; then
	(( ${#files[@]} == 1 )) || die '--cat requires exactly one file after --file'
	root_args+=(-b -q)
else
	(( ${#files[@]} == 2 )) || die '--file requires exactly two paths for comparison'
	[[ -n $target ]] || die '--target is required for comparison'
	second=${files[1]}
fi

first_arg=$(cpp_string "${files[0]}") || exit 1
second_arg=$(cpp_string "$second") || exit 1
target_arg=$(cpp_string "$target") || exit 1
exec root "${root_args[@]}" "$script_dir/compare_histos.C($first_arg,$second_arg,$target_arg,$mode,$log,$list,$smooth)"
