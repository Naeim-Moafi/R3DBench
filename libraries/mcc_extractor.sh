#!/bin/bash
grep 'All'  "$1" | cut -d ',' -f 7
