#!/bin/bash
# re-record every #500 whole-repertoire run (-vsearch-rec dirs) and every af1-rec run with 'groups_all' (afrec-g.json), then on top of kcxc:
#  kcxcgi: I1 only on every read (groups_all, no 23-mutation cap), on kcxc's link output
#  kcxcga: prototype, link and I1 all on every read
cd /tmp/dralph/alrm/af
cat kc-ratio-dirs.txt | xargs -P 6 -I{} bash replay_g_wr.sh {} > rec_g_wr.log 2>&1
grep -c SAME rec_g_wr.log; grep -v SAME rec_g_wr.log | head
export PARTIS_AF_COLLAPSE=vsearch
for O in $(find rep/af1-rec -name score.json | sed 's|/score.json||'); do
  echo "$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])") $(readlink -f $O)"
done | xargs -P 10 -L 1 bash replay_g.sh > rec_g_af1.log 2>&1
echo REC-DONE
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxc kcxcgi $P --afrec $O/afrec-g.json --groups-all --max-n-mutes 1000"; done | xargs -P 10 -L 1 bash i1_var.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcga $P --link-closest --afrec $O/afrec-g.json --groups-all --max-n-mutes 1000"; done | xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec AFREC=afrec-g.json
IN_TAG=kcxc I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcxcgi $P --link-closest > af1rec_li_kcxcgi.log 2>&1
bash af1_var.sh kcxcga $P --groups-all --max-n-mutes 1000 > af1rec_kcxcga.log 2>&1
bash af1_li.sh kcxcga $P --link-closest --groups-all --max-n-mutes 1000 > af1rec_li_kcxcga.log 2>&1
echo ALLDONE
