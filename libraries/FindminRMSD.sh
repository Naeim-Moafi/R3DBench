#!/bin/bash
grep 'min' "$1" | cut -d ' ' -f 3
