import matplotlib.pyplot as plt
import pandas as pd
import math
import numpy as np

    # temperature comparison
temp_19 = pd.read_csv("/Users/victoriatreder/Documents/DATA/19 Sonde - temperature.csv")
temp_20 = pd.read_csv("/Users/victoriatreder/Documents/DATA/20 Sonde - temperature.csv")
temp_19_error = (0.122/math.sqrt(998))
temp_20_error = (0.17/math.sqrt(998))
temp_19["datetime"] = pd.to_datetime(temp_19["DATE (M/d/yyyy)"] + " " + temp_19["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
temp_20["datetime"] = pd.to_datetime(temp_20["DATE (M/d/yyyy)"] + " " + temp_20["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
#plt.plot(temp_19["datetime"], temp_19["TEMP °C"], label = "Sonde 19")
#plt.fill_between(temp_19["datetime"],
#                 temp_19["TEMP °C"] - temp_19_error, temp_19["TEMP °C"] + temp_19_error,
#                 alpha = 0.2)
#plt.plot(temp_20["datetime"], temp_20["TEMP °C"], label = "Sonde 20")
#plt.fill_between(temp_20["datetime"],
#                 temp_20["TEMP °C"] - temp_20_error, temp_20["TEMP °C"] + temp_20_error,
#                 alpha = 0.2)
#plt.xlabel("Time")
#plt.ylabel("Temperature (°C)")
#plt.title("Temperature Comparison")
#plt.legend()
#plt.gcf().autofmt_xdate()
#plt.show()

    # chlorophyll comparison
chloro_19 = pd.read_csv("/Users/victoriatreder/Documents/DATA/19 Sonde - chlorophyll.csv")
chloro_20 = pd.read_csv("/Users/victoriatreder/Documents/DATA/20 Sonde - chlorophyll.csv")
chloro_19_error = (0.01/math.sqrt(998))
chloro_20_error = (0.03/math.sqrt(998))
chloro_19["datetime"] = pd.to_datetime(chloro_19["DATE (M/d/yyyy)"] + " " + chloro_19["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
chloro_20["datetime"] = pd.to_datetime(chloro_20["DATE (M/d/yyyy)"] + " " + chloro_20["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
#plt.plot(chloro_19["datetime"], chloro_19["CHLOROPHYLL RFU"], label = "Sonde 19", linewidth = 0.5)
#plt.fill_between(chloro_19["datetime"],
#                 chloro_19["CHLOROPHYLL RFU"] - chloro_19_error, chloro_19["CHLOROPHYLL RFU"] + chloro_19_error,
#                 alpha = 0.2)
#plt.plot(chloro_20["datetime"], chloro_20["CHLOROPHYLL RFU"], label = "Sonde 20", linewidth = 0.5)
#plt.fill_between(chloro_20["datetime"],
#                 chloro_20["CHLOROPHYLL RFU"] - chloro_20_error, chloro_20["CHLOROPHYLL RFU"] + chloro_20_error,
#                 alpha = 0.2)
#plt.xlabel("Time")
#plt.ylabel("Chlorophyll (RFU)")
#plt.title("Chlorophyll Comparison")
#plt.legend()
#plt.gcf().autofmt_xdate()
#plt.show()

    # nitrate (NO3) comparison
no3_19 = pd.read_csv("/Users/victoriatreder/Documents/DATA/19 Sonde - NO3.csv")
no3_20 = pd.read_csv("/Users/victoriatreder/Documents/DATA/20 Sonde - NO3.csv")
no3_19_error = (0.39/math.sqrt(998))
no3_20_error = (1.81/math.sqrt(998))
no3_19["datetime"] = pd.to_datetime(no3_19["DATE (M/d/yyyy)"] + " " + no3_19["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
no3_20["datetime"] = pd.to_datetime(no3_20["DATE (M/d/yyyy)"] + " " + no3_20["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
#plt.plot(no3_19["datetime"], no3_19["NITRALED MG/L"], label = "Sonde 19")
#plt.fill_between(no3_19["datetime"],
#                 no3_19["NITRALED MG/L"] - no3_19_error, no3_19["NITRALED MG/L"] + no3_19_error,
#                 alpha = 0.2)
#plt.plot(no3_20["datetime"], no3_20["NITRALED MG/L"], label = "Sonde 20")
#plt.fill_between(no3_20["datetime"],
#                 no3_20["NITRALED MG/L"] - no3_20_error, no3_20["NITRALED MG/L"] + no3_20_error,
#                 alpha = 0.2)
#plt.xlabel("Time")
#plt.ylabel("Nitrate (mg/L)")
#plt.title("Nitrate Comparison")
#plt.legend()
#plt.gcf().autofmt_xdate()
#plt.show()

    # dissolved oxygen (DO) comparison
do_19 = pd.read_csv("/Users/victoriatreder/Documents/DATA/19 Sonde - DO.csv")
do_20 = pd.read_csv("/Users/victoriatreder/Documents/DATA/20 Sonde - DO.csv")
do_19_error = (0.16/math.sqrt(998))
do_20_error = (0.05/math.sqrt(998))
do_19["datetime"] = pd.to_datetime(do_19["DATE (M/d/yyyy)"] + " " + do_19["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
do_20["datetime"] = pd.to_datetime(do_20["DATE (M/d/yyyy)"] + " " + do_20["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
#plt.plot(do_19["datetime"], do_19["ODO MG/L"], label = "Sonde 19")
#plt.fill_between(do_19["datetime"],
#                 do_19["ODO MG/L"] - do_19_error, do_19["ODO MG/L"] + do_19_error,
#                 alpha = 0.2)
#plt.plot(do_20["datetime"], do_20["ODO MG/L"], label = "Sonde 20")
#plt.fill_between(do_20["datetime"],
#                 do_20["ODO MG/L"] - do_20_error, do_20["ODO MG/L"] + do_20_error,
#                 alpha = 0.2)
#plt.xlabel("Time")
#plt.ylabel("Dissolved Oxygen (mg/L)")
#plt.title("Dissolved Oxygen Comparison")
#plt.legend()
#plt.gcf().autofmt_xdate()
#plt.show()

    # pH comparison
ph_19 = pd.read_csv("/Users/victoriatreder/Documents/DATA/19 Sonde - pH.csv")
ph_20 = pd.read_csv("/Users/victoriatreder/Documents/DATA/20 Sonde - pH.csv")
ph_19_error = (0.06/math.sqrt(998))
ph_20_error = (0.08/math.sqrt(998))
ph_19["datetime"] = pd.to_datetime(ph_19["DATE (M/d/yyyy)"] + " " + ph_19["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
ph_20["datetime"] = pd.to_datetime(ph_20["DATE (M/d/yyyy)"] + " " + ph_20["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
#plt.plot(ph_19["datetime"], ph_19["PH"], label = "Sonde 19")
#plt.fill_between(ph_19["datetime"],
#                 ph_19["PH"] - 0.05, ph_19["PH"] + 0.05,
#                 alpha = 0.2)
#plt.plot(ph_20["datetime"], ph_20["PH"], label = "Sonde 20")
#plt.fill_between(ph_20["datetime"],
#                 ph_20["PH"] - 0.05, ph_20["PH"] + 0.05,
#                 alpha = 0.2)
#plt.xlabel("Time")
#plt.ylabel("pH")
#plt.title("pH Comparison")
#plt.legend()
#plt.gcf().autofmt_xdate()
#plt.show()

    # oxygen reduction potential (ORP) comparison
orp_19 = pd.read_csv("/Users/victoriatreder/Documents/DATA/19 Sonde - ORP.csv")
orp_20 = pd.read_csv("/Users/victoriatreder/Documents/DATA/20 Sonde - ORP.csv")
orp_19_error = (1.8/math.sqrt(998))
orp_20_error = (9.9/math.sqrt(998))
orp_19["datetime"] = pd.to_datetime(orp_19["DATE (M/d/yyyy)"] + " " + orp_19["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
orp_20["datetime"] = pd.to_datetime(orp_20["DATE (M/d/yyyy)"] + " " + orp_20["TIME (h:mm:ss tt)"],
                                   format = "%m/%d/%Y %I:%M:%S %p")
#plt.plot(orp_19["datetime"], orp_19["ORP MV"], label = "Sonde 19")
#plt.fill_between(orp_19["datetime"],
#                 orp_19["ORP MV"] - 0.05, orp_19["ORP MV"] + 0.05,
#                 alpha = 0.2)
#plt.plot(orp_20["datetime"], orp_20["ORP MV"], label = "Sonde 20")
#plt.fill_between(orp_20["datetime"],
#                 orp_20["ORP MV"] - 0.05, orp_20["ORP MV"] + 0.05,
#                 alpha = 0.2)
#plt.xlabel("Time")
#plt.ylabel("Oxygen Reduction Potential (mV)")
#plt.title("Oxygen Reduction Potential Comparison")
#plt.legend()
#plt.gcf().autofmt_xdate()
#plt.show()

labels = ["T1", "T2", "T3", "T4", "T5", "T6", "C1"]
day0 = np.array([0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5])
day21 = np.array([7.33, 5.33, 5.37, 2.82, 2.54, 2.11, 1.49])
error = np.array([0.39, 0.47, 0.18, 0.51, 0.42, 0.27, 0.10])

# X values (time points)
x = np.array([0, 21])

plt.figure(figsize=(8, 5))

# Plot each sample
for i, label in enumerate(labels):
    y = np.array([day0[i], day21[i]])
   
    # Assume error applies to Day 21; no error at Day 0
    y_err = np.array([0, error[i]])
   
    plt.plot(x, y, marker='o', label=label)
   
    plt.fill_between(
        x,
        y - y_err,
        y + y_err,
        alpha=0.2)

plt.xticks([0, 21], ["Day 0", "Day 21"])
plt.xlabel("Time (days)")
plt.ylabel("Root length (cm)")
plt.title("Round 2 Allium Fistulosum Root Growth")
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
plt.grid(True)

plt.tight_layout()
plt.show()