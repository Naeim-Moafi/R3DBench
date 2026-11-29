#!/bin/bash
FILENAME="$1"
if ! [  -s "$1" ]
then
	echo "there is no file to be proceed"
	exit
fi
DIRLOCATION="$(dirname $FILENAME)"
CONSENSUS_FILENAME="${1%.*}.consensus"
CONSENSUS_SCORE="${1%.*}.score"
CONSENSUS_CSV="$DIRLOCATION/final_log.csv"
SSFINAL_CSV="$DIRLOCATION/final_log.ss"
COUNTER="${1%.*}.count"

ss_compare(){
	sed -e '$d' -e '1d' "$1" > "$2"
	local sequence="$(head -1 "$1")"
	echo "$sequence"> "$DIRLOCATION/sequence.seq"
	local reference="$(tail -1 "$1" | cut -d ',' -f 1)"
	echo "$reference"> "$DIRLOCATION/reference.ss"

	while IFS= read -r line
	do
		struct=$(awk -F ',' '{print $1}'<<<"$line")
		method=$(awk -F ',' '{print $2}'<<<"$line")
		echo "$struct" > "$DIRLOCATION/$method".ss
		 # ./ss_compare_all_lastVersion/ss_compare_all -t "$DIRLOCATION/$method".ss \
		 # -s "$DIRLOCATION/sequence.seq" -r "$DIRLOCATION/reference.ss" \
		 # -o "$DIRLOCATION/$method" -d
		 ./1dsimscore/1DSimScore -q "$DIRLOCATION/$method.ss" \
		 -r "$DIRLOCATION/reference.ss" -d -o "$DIRLOCATION/$method"
		 score_extension="_c_allScores.dat"
		 mv "$DIRLOCATION/$method" "$DIRLOCATION/$method$score_extension"
	done< "$2"

}

if [ -s "$COUNTER" ]
then
	counter="$(cat $COUNTER)"
else
	echo 1 > "$COUNTER"
	counter=0
fi


LENGTH="$(cat "$FILENAME" | jq '.structures|length')"
rm -f "$CONSENSUS_FILENAME" "$CONSENSUS_CSV"
sequence=$(cat $FILENAME | jq --raw-output '.sequence')
set -x
cat $FILENAME
SEQUENCE_LENGTH=${#sequence}
STRUCT_NOTGIVEN="$(printf '%.0s@' $(seq 1 $SEQUENCE_LENGTH) )"
set +x
echo "$sequence" > "$CONSENSUS_CSV"


for index in $(seq 0 $[LENGTH - 1] ) ; do
	weight="$(cat $FILENAME | jq --raw-output --argjson index $index '.structures[$index].weight')"
	method="$(cat $FILENAME | jq --raw-output --argjson index $index '.structures[$index].method')"
	structure=$(cat $FILENAME | jq --raw-output --argjson index $index '.structures[$index].structure')
	score=$(cat $FILENAME | jq --raw-output --argjson index $index '.structures[$index].score')
	value=$(cat $FILENAME | jq --raw-output --argjson index $index '.structures[$index].value')
	type=$(cat $FILENAME | jq --raw-output --argjson index $index '.structures[$index].type')
	echo "$structure,$method,$weight,$score,$value,$type" >> "$CONSENSUS_CSV"
	((wight--))
	for i in $(seq 1 $weight ) ; do
		echo "$structure" >> "$CONSENSUS_FILENAME"

	done
done
#con_pair="$(./SS_consensus/find_SS_consensus "$CONSENSUS_FILENAME" .5 2>/dev/null| grep -A1 ">consensus_pairs_unique_single_line" | tail -n 1 )"
#Farhang Sed
sed  -i '/^$/d'  "$CONSENSUS_FILENAME"


con_pair="$(./SS_consensus/find_SS_consensus "$CONSENSUS_FILENAME" .5 | grep -A1 ">consensus_pairs_unique_single_line" | tail -n 1 )"
CONSENSUS_OUTPUT="$(mktemp)"
./SS_consensus/find_SS_consensus "$CONSENSUS_FILENAME" .5 2> /dev/null 1> "$CONSENSUS_OUTPUT"
#con_pair="$(sed -n  '/>consensus_pairs_unique_single_line/{n;s/./\"&\",/g;s/,$//;p}' "$CONSENSUS_OUTPUT")"
con_pair1="$(sed -n  '/>consensus_pairs_unique_single_line/{n;s/./&,/g;s/,$//;p}' "$CONSENSUS_OUTPUT")"
con_score="$(sed -n  '/>consensus_pairs_unique_single_line/{n;n;n;s/./&,/g;s/,$//;p}' "$CONSENSUS_OUTPUT")"
((counter++))
cp "$CONSENSUS_OUTPUT" "$DIRLOCATION/consensus$counter.log"

echo "$con_pair1" > "$CONSENSUS_SCORE"
echo "$con_score" >> "$CONSENSUS_SCORE"
echo "$counter" > "$COUNTER"
#to do , read the energy, score and e-v from the jason
echo "${con_pair:-$STRUCT_NOTGIVEN},consensus$counter,1,-,-,-" >> "$CONSENSUS_CSV"
cp "$CONSENSUS_SCORE" "$DIRLOCATION/graph_farhang"
./heatmap_generator.py -f "$CONSENSUS_SCORE" -d "$DIRLOCATION" -c "$counter"
ss_compare "$CONSENSUS_CSV"  "$SSFINAL_CSV"
#../../../1dsimscore/1DSimScore -r reference.ss -q ContextFold.ss -d -o ContextFold
