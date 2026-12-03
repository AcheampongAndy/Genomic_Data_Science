#!/usr/bin/env python3

from sequences import sequences

def numOfRecords(filename):
    num = len(sequences(filename))

    return ("The number of records in %s is %d" %(filename, num))
