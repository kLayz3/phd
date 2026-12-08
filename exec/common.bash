# Register aliases, a callback, and its number of arguments.
declare -A OPT_HANDLERS=()
declare -A OPT_ARITY=()

register_opt() {
	if (( $# != 4 )) ||
		[[ ! $1 =~ ^[[:alpha:]]$ || ! $2 =~ ^[[:alpha:]][[:alnum:]_-]*$ ||
			! $4 =~ ^(0|[1-9][0-9]*|dyn)$ ]]; then
		printf '%s\n' 'register_opt expects SHORT LONG HANDLER and an argument count or dyn.' >&2
		exit 67
	fi

	# A fixed count takes exactly that many arguments. dyn stops at the next
	# option-shaped token or --. The callback receives the values as "$@".
	local short="-$1" long="--$2" handler=$3 arity=$4
	OPT_HANDLERS[$short]=$handler
	OPT_HANDLERS[$long]=$handler
	OPT_ARITY[$short]=$arity
	OPT_ARITY[$long]=$arity
}

parse_opts() {
	local arg opt handler arity need candidate match
	local cluster=
	local -a values
	rest_args=()
	rest=

	while (( $# )) || [[ -n $cluster ]]; do
		values=()
		if [[ -z $cluster ]]; then
			arg=$1
			shift
			case "$arg" in
				--)
					rest_args+=("$@")
					break
					;;
				--*)
					opt=${arg%%=*}
					if [[ $arg == *=* ]]; then
						values+=("${arg#*=}")
					fi
					;;
				-?*)
					cluster=${arg#-}
					;;
				*)
					rest_args+=("$arg")
					continue
					;;
			esac
		fi
		if [[ -n $cluster ]]; then
			opt=-${cluster:0:1}
			cluster=${cluster:1}
		fi

		handler=${OPT_HANDLERS[$opt]-}
		# Keep GNU getopt's unique long-option abbreviations.
		if [[ -z $handler && $opt == --?* ]]; then
			match=
			for candidate in "${!OPT_HANDLERS[@]}"; do
				[[ $candidate == "$opt"* ]] || continue
				if [[ -n $match ]]; then
					printf "parse_opts: ambiguous option '%s'\n" "$opt" >&2
					return 1
				fi
				match=$candidate
			done
			if [[ -n $match ]]; then
				opt=$match
				handler=${OPT_HANDLERS[$opt]}
			fi
		fi
		if [[ -z $handler ]]; then
			printf "parse_opts: unknown option '%s'\n" "$opt" >&2
			return 1
		fi
		arity=${OPT_ARITY[$opt]}

		if [[ $arity != 0 && -n $cluster ]]; then
			values+=("$cluster")
			cluster=
		fi

		if [[ $arity == dyn ]]; then
			while (( $# )) && [[ $1 != -- && $1 != -[[:alpha:]]* && $1 != --[[:alpha:]]* ]]; do
				values+=("$1")
				shift
			done
		else
			need=$(( arity - ${#values[@]} ))
			if (( need < 0 )); then
				printf "parse_opts: '%s' takes no arguments\n" "$opt" >&2
				return 1
			fi
			if (( $# < need )); then
				printf "parse_opts: '%s' requires %s argument(s)\n" "$opt" "$arity" >&2
				return 1
			fi
			values+=("${@:1:need}")
			shift "$need"
		fi
		"$handler" "${values[@]}" || return
	done

	# Keep the string for display and the array for forwarding arguments.
	rest="${rest_args[*]}"
}

# This function will just return a 0 on `no`. Won't promptly exit.
ask_to_proceed () {
	do_it=
	read -p "Do you wish to proceed? [yY]=yes, anything else=no : " -n 1 yy
	echo
	if [[ $yy =~ ^[yY]$ ]]; then
		do_it=1
	else
		echo -e "Won't proceed, I promise. Continuing on ..."
		do_it=0
	fi
}

# welp
die() {
	printf '%s: %s\n' "${0##*/}" "$*" >&2
	exit 2
}

num_re='^[0-9]+$'
