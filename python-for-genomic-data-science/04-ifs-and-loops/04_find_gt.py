"""Laboratory 4.4: Find every GT pattern using a while loop."""

dna = "AGTCCGTAGT"
position = dna.find("GT")

while position != -1:
    print("GT found at position", position)
    position = dna.find("GT", position + 1)
