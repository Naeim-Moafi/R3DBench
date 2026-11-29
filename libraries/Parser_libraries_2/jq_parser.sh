#! /usr/bin/env bash 
FILENAME="$1"
OUTPUT="$2"
while read -r pair
do
	max_weight="$(grep "$pair" "$FILENAME" | cut -d ',' -f 5|sort|tail -n1)"
	
	echo "$pair,$max_weight">>"$OUTPUT"
done <<< "$(cat "$FILENAME"|cut -d ',' -f 1,2,3,4|sort|uniq)"
